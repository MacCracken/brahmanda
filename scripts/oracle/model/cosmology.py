"""cosmology.rs in binary64 (ADR 004): the parameter record, its validation, the presets and the filter windows.

The record's derived fields are 1.0.1's formulas in its operation order. The presets and constants are P3's accepted values
(ADR 003 rows 14-23), read from constants.py, which rounds each source's exact value once. The top-hat window's series is R2's:
see `TOPHAT_TERMS` and `TOPHAT_SWITCH`, which P4 chose.
"""
import math
from fractions import Fraction
from typing import NamedTuple

import constants as P3
import mpfr_ref as M

from . import num as N

PI = math.pi
MPC_KM, G = P3.value("MPC_KM"), P3.value("G")
TOPHAT, GAUSSIAN, SHARP_K = 0, 1, 2             # FilterFunction, append-only


class Cosmology(NamedTuple):
    h: float
    omega_m: float
    omega_b: float
    omega_k: float
    omega_r: float
    n_s: float
    sigma_8: float
    w0: float
    wa: float
    t_cmb: float
    h0_si: float
    rho_crit: float
    omega_lambda: float


def from_valid_params(h, omega_m, omega_b, omega_k, omega_r, n_s, sigma_8, w0, wa, t_cmb):
    h0_si = h * 100.0 / MPC_KM
    rho_crit = 3.0 * h0_si * h0_si / (8.0 * PI * G)
    omega_lambda = 1.0 - omega_m - omega_k - omega_r
    return Cosmology(h, omega_m, omega_b, omega_k, omega_r, n_s, sigma_8, w0, wa, t_cmb, h0_si, rho_crit, omega_lambda)


def new(h, omega_m, omega_b, omega_k, omega_r, n_s, sigma_8, w0, wa, t_cmb):
    """Cosmology::new: the checks in 1.0.1's order, each with its message."""
    if not (math.isfinite(h) and h > 0.0):
        raise N.invalid_structure("Cosmology: h must be positive and finite")
    if not (math.isfinite(omega_m) and omega_m >= 0.0):
        raise N.invalid_structure("Cosmology: omega_m must be non-negative and finite")
    if not (math.isfinite(omega_b) and 0.0 <= omega_b <= omega_m):
        raise N.invalid_structure("Cosmology: omega_b must be in [0, omega_m]")
    if not math.isfinite(omega_k):
        raise N.invalid_structure("Cosmology: omega_k must be finite")
    if not (math.isfinite(omega_r) and omega_r >= 0.0):
        raise N.invalid_structure("Cosmology: omega_r must be non-negative and finite")
    if not math.isfinite(n_s):
        raise N.invalid_structure("Cosmology: n_s must be finite")
    if not (math.isfinite(sigma_8) and sigma_8 > 0.0):
        raise N.invalid_structure("Cosmology: sigma_8 must be positive and finite")
    if not (math.isfinite(w0) and math.isfinite(wa)):
        raise N.invalid_structure("Cosmology: w0 and wa must be finite")
    if not (math.isfinite(t_cmb) and t_cmb > 0.0):
        raise N.invalid_structure("Cosmology: t_cmb must be positive and finite")
    made = from_valid_params(h, omega_m, omega_b, omega_k, omega_r, n_s, sigma_8, w0, wa, t_cmb)
    if not math.isfinite(made.rho_crit):
        raise N.invalid_structure("Cosmology: h is so large that the critical density is not finite")
    if not math.isfinite(made.omega_lambda):
        raise N.invalid_structure("Cosmology: omega_m, omega_k and omega_r must leave omega_lambda finite")
    return made


def _preset(fn):
    return [P3.preset_value(fn, f) for f in P3.PRESET_FIELDS]


def planck2018():
    return from_valid_params(*_preset("planck2018"))


def wmap9():
    return from_valid_params(*_preset("wmap9"))


# ── the windows ─────────────────────────────────────────────────────────────────────────────────────────────────────

TOPHAT_SWITCH = 2.0             # R2: the series below |x| = 2, the closed form from 2 (P4)
TOPHAT_TERMS = 14               # W's series through x^26, W′'s through x^25 (P4)


def _series(n):
    """W(x) = 3(sin x − x cos x)/x³ = Σ c_k x^2k with c_k = (−1)^k 3(2k + 2)/(2k + 3)!, each rounded once; and W′'s 2k c_k."""
    c = [(-1) ** k * Fraction(3 * (2 * k + 2), math.factorial(2 * k + 3)) for k in range(n)]
    return [M.round_exact(x) for x in c], [M.round_exact(2 * k * c[k]) for k in range(1, n)]


TOPHAT_W, TOPHAT_DW = _series(TOPHAT_TERMS)


def _horner(coefficients, y):
    acc = coefficients[-1]
    for c in reversed(coefficients[:-1]):
        acc = acc * y + c
    return acc


def window(filter_, x):
    """FilterFunction::window (R2: the series reaches TOPHAT_SWITCH). A number that is no FilterFunction gives a NaN: the port's
    window has no error code, and a NaN is how it refuses one (ADR 003 row 6)."""
    if filter_ == TOPHAT:
        if abs(x) < TOPHAT_SWITCH:
            return _horner(TOPHAT_W, x * x)
        s, c = N.sin_cos(x)
        return 3.0 * (s - x * c) / (x * x * x)
    if filter_ == GAUSSIAN:
        return N.exp(-x * x / 2.0)
    if filter_ == SHARP_K:
        return 1.0 if x < 1.0 else 0.0
    return math.nan


def tophat_window_deriv(x):
    """dW/dx (R2)."""
    if abs(x) < TOPHAT_SWITCH:
        return x * _horner(TOPHAT_DW, x * x)
    s, c = N.sin_cos(x)
    return 3.0 * ((x * x - 3.0) * s + 3.0 * x * c) / (x * x * x * x)


def window_101(filter_, x):
    """1.0.1's window: the series to x⁸ below 0.1."""
    if filter_ == TOPHAT:
        if abs(x) < 0.1:
            x2 = x * x
            return 1.0 + x2 * (-1.0 / 10.0 + x2 * (1.0 / 280.0 + x2 * (-1.0 / 15120.0 + x2 / 1330560.0)))
        s, c = N.sin_cos(x)
        return 3.0 * (s - x * c) / (x * x * x)
    return window(filter_, x)


def tophat_window_deriv_101(x):
    if abs(x) < 0.1:
        x2 = x * x
        return x * (-1.0 / 5.0 + x2 * (1.0 / 70.0 + x2 * (-1.0 / 2520.0 + x2 / 166320.0)))
    s, c = N.sin_cos(x)
    return 3.0 * ((x * x - 3.0) * s + 3.0 * x * c) / (x * x * x * x)
