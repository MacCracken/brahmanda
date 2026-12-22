"""power_spectrum.rs's transfer functions, P(k), σ(R) and A_s in binary64 (ADR 004): 1.0.1's formulas in its operation order, but
for the repairs P4 settled. σ²(R) is the whole integral (R5), and so is its slope's (R6), each in the parts the truth uses:
- below k_lo the closed leading term Δ²(k_lo) w(k_lo R)/(3 + n_s + p), where Δ² goes as k^(3+n_s) and the window's weight w as x^p;
  T(k) ≈ 1 − 440q² there, so k_lo has to be small enough for 440 q² times the head's share of the integral to vanish;
- from k_lo to x = kR = X1, hisab's rule over u = ln k, in panels no wider than LOW_WIDTH;
- above X1 the top hat's W² = N + O exactly: N = (9/2)(x² + 1)/x⁶ by hisab's rule over s = ln(x/X1), in panels no wider than
  SMOOTH_WIDTH, up to S = ln(max(1, R K_TURN/X1)) + SMOOTH_NATS/(5 − n_s): past the transfer function's turnover, then as far as the
  integrand, which falls as x^(n_s − 5), takes to drop SMOOTH_NATS e-folds;
- O = (9/2)((x² − 1) cos 2x − 2x sin 2x)/x⁶ by hisab's rule over half periods of length π/2, OSC_HALVES of them, whose partial sums
  are then averaged OSC_AVERAGES times (Euler's transform of an alternating series).
`_101` keeps 1.0.1's own σ² (5-point Gauss-Legendre over a cut range) for --old.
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
LOW_WIDTH = 1.0                 # the widest ln k panel below X1 (P4)
K_TURN = 1.0                    # h/Mpc, past the transfer function's turnover
SMOOTH_NATS = 45.0              # N's tail stops where the integrand has fallen this many e-folds (P4)
SMOOTH_WIDTH = 1.0
OSC_HALVES = 48                 # half periods of O summed, then averaged (P4)
OSC_AVERAGES = 24
N_S_RANGE = (-3.0, 4.0)        # the top hat's documented range, decided 2026-12-21: (−3, 4]. Its integral converges to 5, but past
                                # about 4.4 the smooth tail's k^(3+n_s) overflows


# ── Eisenstein & Hu ─────────────────────────────────────────────────────────────────────────────────────────────────

class EhNoWiggle:
    def __init__(self, omega_m, omega_b, h, t_cmb):
        theta = t_cmb / 2.7
        wm = omega_m * h * h
        wb = omega_b * h * h
        fb = omega_b / omega_m
        self.s_mpc = 44.5 * N.ln(9.83 / wm) / N.sqrt(1.0 + 10.0 * N.powf(wb, 0.75))
        self.alpha_gamma = 1.0 - 0.328 * N.ln(431.0 * wm) * fb + 0.38 * N.ln(22.3 * wm) * fb * fb
        self.h, self.theta2, self.omega_m_h = h, theta * theta, omega_m * h

    def transfer(self, k_h):
        ks = 0.43 * k_h * self.h * self.s_mpc
        ks2 = ks * ks
        gamma_eff = self.omega_m_h * (self.alpha_gamma + (1.0 - self.alpha_gamma) / (1.0 + ks2 * ks2))
        q = k_h * self.theta2 / gamma_eff
        l0 = N.ln(2.0 * EULER + 1.8 * q)
        c0 = 14.2 + 731.0 / (1.0 + 62.5 * q)
        return l0 / (l0 + c0 * q * q)


class EhWiggle:
    def __init__(self, omega_m, omega_b, h, t_cmb):
        theta = t_cmb / 2.7
        wm = omega_m * h * h
        wb = omega_b * h * h
        f_b = omega_b / omega_m
        f_c = 1.0 - f_b
        z_eq = 2.5e4 * wm * N.powi(theta, -4)
        k_eq = 7.46e-2 * wm * N.powi(theta, -2)
        a1 = N.powf(46.9 * wm, 0.670) * (1.0 + N.powf(32.1 * wm, -0.532))
        a2 = N.powf(12.0 * wm, 0.424) * (1.0 + N.powf(45.0 * wm, -0.582))
        alpha_c = N.powf(a1, -f_b) * N.powf(a2, -N.powi(f_b, 3))
        b1_c = 0.944 / (1.0 + N.powf(458.0 * wm, -0.708))
        b2_c = N.powf(0.395 * wm, -0.0266)
        beta_c = 1.0 / (1.0 + b1_c * (N.powf(f_c, b2_c) - 1.0))
        self.h, self.f_b, self.f_c, self.k_eq = h, f_b, f_c, k_eq
        self.s = self.k_silk = self.alpha_b = self.beta_b = self.beta_node = 0.0
        self.alpha_c, self.beta_c = alpha_c, beta_c
        if f_b == 0.0:
            return
        b1_d = 0.313 * N.powf(wm, -0.419) * (1.0 + 0.607 * N.powf(wm, 0.674))
        b2_d = 0.238 * N.powf(wm, 0.223)
        z_d = 1291.0 * N.powf(wm, 0.251) / (1.0 + 0.659 * N.powf(wm, 0.828)) * (1.0 + b1_d * N.powf(wb, b2_d))
        r_coeff = 31.5e3 * wb * N.powi(theta, -4)
        r_eq = r_coeff / z_eq
        r_d = r_coeff / z_d
        self.s = (2.0 / (3.0 * k_eq)) * N.sqrt(6.0 / r_eq) * N.ln((N.sqrt(1.0 + r_d) + N.sqrt(r_d + r_eq)) / (1.0 + N.sqrt(r_eq)))
        self.k_silk = 1.6 * N.powf(wb, 0.52) * N.powf(wm, 0.73) * (1.0 + N.powf(10.4 * wm, -0.95))
        y = (1.0 + z_eq) / (1.0 + z_d)
        g_y = eh_g(y) if not OLD_G else eh_g_101(y)
        self.alpha_b = 2.07 * k_eq * self.s * N.powf(1.0 + r_d, -0.75) * g_y
        self.beta_node = 8.41 * N.powf(wm, 0.435)
        self.beta_b = 0.5 + f_b + (3.0 - 2.0 * f_b) * N.sqrt(N.powi(17.2 * wm, 2) + 1.0)

    def t0_tilde(self, k, alpha, beta):
        q = k / (13.41 * self.k_eq)
        c = 14.2 / alpha + 386.0 / (1.0 + 69.9 * N.powf(q, 1.08))
        l = N.ln(EULER + 1.8 * beta * q)  # noqa: E741
        return l / (l + c * q * q)

    def transfer(self, k_h):
        k = k_h * self.h
        if self.f_b == 0.0:
            return self.t0_tilde(k, 1.0, 1.0)
        ks = k * self.s
        f = 1.0 / (1.0 + N.powi(ks / 5.4, 4))
        t_c = f * self.t0_tilde(k, 1.0, self.beta_c) + (1.0 - f) * self.t0_tilde(k, self.alpha_c, self.beta_c)
        s_tilde = self.s / N.cbrt(1.0 + N.powi(self.beta_node / ks, 3))
        x = k * s_tilde
        j0 = 1.0 if abs(x) < 1e-8 else N.sin(x) / x
        t_b = (self.t0_tilde(k, 1.0, 1.0) / (1.0 + N.powi(ks / 5.2, 2))
               + self.alpha_b / (1.0 + N.powi(self.beta_b / ks, 3)) * N.exp(-N.powf(k / self.k_silk, 1.4))) * j0
        return self.f_b * t_b + self.f_c * t_c


OLD_G = False
G_SERIES_FROM = 0.5             # R22: G(y) by its series from y = 0.5; below, the closed form cancels at most 11× (P4)
G_TERMS = 90                    # u² ≤ 2/3 there, and term n is under (2/3)^n / n of the first


def eh_g_101(y):
    sqrt_1py = N.sqrt(1.0 + y)
    return y * (-6.0 * sqrt_1py + (2.0 + 3.0 * y) * N.ln((sqrt_1py + 1.0) / (sqrt_1py - 1.0)))


_G_C = [P3.M.round_exact(P3.Q(4 * n, (2 * n + 1) * (2 * n + 3))) for n in range(1, 1 + G_TERMS)]


def eh_g(y):
    """EH98 Eq. 15's G(y) = y[−6√(1+y) + (2 + 3y) ln((√(1+y) + 1)/(√(1+y) − 1))]. R22: its two terms cancel to leading order (by
    150× at Planck's y ≈ 3, more as y grows). With u = 1/√(1+y), ln(…) = 2 atanh u and 2 + 3y = 3/u² − 1, so the bracket is
    2 Σ_{n≥1} 4n u^(2n+1)/((2n+1)(2n+3)), every term positive. From G_SERIES_FROM up it is summed by Horner's rule in u²."""
    if y < G_SERIES_FROM:
        return eh_g_101(y)
    u = 1.0 / N.sqrt(1.0 + y)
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


def _low(r, tf, n_s, weight, p):
    """∫₀^(X1/R) Δ²(k) weight(kR) d ln k, the weight going as x^p at 0: the leading term below k_lo, then the rule over ln k."""
    k_lo = N.min_(K_LO_Q, K_LO_X / r)
    u_lo, u_hi = N.ln(k_lo), N.ln(X1 / r)
    head = delta2_raw(u_lo, n_s, tf) * weight(k_lo * r) / (3.0 + n_s + p)
    body = gauss_legendre(lambda u: delta2_raw(u, n_s, tf) * weight(N.exp(u) * r), u_lo, u_hi, _panels(u_hi - u_lo, LOW_WIDTH))
    return head + body


def sigma2_unnormalized(r, c, filter_=MC.TOPHAT):
    require_matter(c)
    _n_s_ok(c, "sigma_r", filter_ == MC.TOPHAT)           # outside, the integral diverges: A_s is then NaN
    tf = EhNoWiggle(c.omega_m, c.omega_b, c.h, c.t_cmb)
    n_s = c.n_s
    if filter_ == MC.SHARP_K:
        k_lo = N.min_(K_LO_Q, K_LO_X / r)
        u_lo, u_hi = N.ln(k_lo), N.ln(1.0 / r)
        if u_hi <= u_lo:
            return delta2_raw(u_hi, n_s, tf) / (3.0 + n_s)
        return delta2_raw(u_lo, n_s, tf) / (3.0 + n_s) + gauss_legendre(
            lambda u: delta2_raw(u, n_s, tf), u_lo, u_hi, _panels(u_hi - u_lo, LOW_WIDTH))
    if filter_ == MC.GAUSSIAN:
        k_lo = N.min_(K_LO_Q, K_LO_X / r)
        u_lo, u_hi = N.ln(k_lo), N.ln(6.5 / r)
        return delta2_raw(u_lo, n_s, tf) / (3.0 + n_s) + gauss_legendre(
            lambda u: delta2_raw(u, n_s, tf) * N.exp(-N.exp(2.0 * u) * r * r), u_lo, u_hi, _panels(u_hi - u_lo, LOW_WIDTH))
    low = _low(r, tf, n_s, lambda x: N.powi(MC.window(MC.TOPHAT, x), 2), 0.0)
    tail = _tail(r, tf, n_s, lambda x: 4.5 * (x * x + 1.0) / N.powi(x, 6),
                 lambda x: 4.5 * ((x * x - 1.0) * N.cos(2.0 * x) - 2.0 * x * N.sin(2.0 * x)) / N.powi(x, 6))
    return low + tail


def dsigma2_dlnr_unnormalized(r, c):
    tf = EhNoWiggle(c.omega_m, c.omega_b, c.h, c.t_cmb)
    n_s = c.n_s
    low = _low(r, tf, n_s, lambda x: 2.0 * MC.window(MC.TOPHAT, x) * MC.tophat_window_deriv(x) * x, 2.0)
    tail = _tail(r, tf, n_s, lambda x: -9.0 * (2.0 * x * x + 3.0) / N.powi(x, 6),
                 lambda x: 9.0 * ((3.0 - 4.0 * x * x) * N.cos(2.0 * x) + (6.0 * x - x * x * x) * N.sin(2.0 * x)) / N.powi(x, 6))
    return low + tail


def _n_s_ok(c, context, tophat=True):
    """The whole integral exists for −3 < n_s, and for the top hat below 5; the top hat's documented range is (−3, 4], the
    maintainer's decision of 2026-12-21 (ADR 003 row 35). Outside, the function refuses, and A_s is NaN."""
    if tophat and not N_S_RANGE[0] < c.n_s <= N_S_RANGE[1]:
        raise N.invalid_structure(f"{context}: n_s must be in (-3, 4] for the top-hat integral")
    if not tophat and not c.n_s > N_S_RANGE[0]:
        raise N.invalid_structure(f"{context}: n_s must be above -3 for the integral to converge")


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
    d = MB.growth_w_norm(z, c) if not old else MB.growth_w_norm(z, c, MB.cpt92_den_101)
    return N.ensure_finite(a_s * N.powf(k, c.n_s) * t * t * d * d, "linear_power_spectrum")


def sigma_r_filter(r, z, c, filter_=MC.TOPHAT, old=False):
    N.require_finite(r, "sigma_r_filter")
    MB.require_redshift(z, "sigma_r_filter", "sigma_r_filter: z must be > -1")
    if r <= 0.0:
        raise N.invalid_structure("sigma_r_filter: radius must be positive")
    if not old:
        _n_s_ok(c, "sigma_r_filter", filter_ == MC.TOPHAT)
    a_s = power_spectrum_amplitude(c, old)
    raw = sigma2_unnormalized_101(r, c, filter_) if old else sigma2_unnormalized(r, c, filter_)
    d = MB.growth_w_norm(z, c) if not old else MB.growth_w_norm(z, c, MB.cpt92_den_101)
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
        d = MB.growth_w_norm(z, c, MB.cpt92_den_101)
    else:
        raw = sigma2_unnormalized(r, c)
        draw = dsigma2_dlnr_unnormalized(r, c)
        d = MB.growth_w_norm(z, c)
    sigma = N.ensure_finite(N.sqrt(a_s * raw) * d, "sigma_r")
    slope = N.ensure_finite(0.5 * draw / raw, "sigma_r slope")
    return sigma, slope
