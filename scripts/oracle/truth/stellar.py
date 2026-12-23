"""The truths of src/stellar.cyr (ADR 010), in Real arithmetic: the mass whose life on the main sequence is the time between two redshifts, and
the redshift a given time before another.

The life is Hurley, Pols & Tout's (2000, MNRAS 315, 543) fit, eqs. 4, 5 and 7, with its coefficients as the decimals of tara's source. x is that of
Hurley's SSE code (zpars(8) of its zcnsts.f), as tara has it: the paper's eq. 6 differs from it by up to 0.84 % between Z = 0.001 and 0.01, less
than the fit's own error. So the coefficients and x are tara's to answer for, and tara_lives.py holds them to its own model. For a whole life there
is no such short formula: it is an input here.
"""
from fractions import Fraction

from model import cosmology as MC
from model import stellar as MS

from . import background as TB
from . import integrate as I
from . import real as T

_STEP = Fraction(1, 2 ** 80)            # of a central difference


def ms_lifetime(mass, metallicity):
    """In millions of years: the larger of μ and x times the time to the base of the giant branch."""
    a = MS.coefficients()
    ze = T.log10(metallicity * 50)

    def poly(k):
        return sum((T.Real(x) * ze ** n for n, x in enumerate(a[k])), T.Real(0))
    m7 = mass ** 7
    t_bgb = (poly(17) + poly(18) * mass ** 4 + poly(19) * T.power(mass, T.Real(Fraction(11, 2))) + m7) / (poly(20) * mass ** 2 + T.Real(a[21]) * m7)
    mu = max(Fraction(1, 2), 1 - max(poly(22) / T.power(mass, T.Real(a[23])), poly(24) + poly(25) / T.power(mass, T.Real(a[26]))) / 100)
    x = max(Fraction(95, 100), Fraction(95, 100) - Fraction(10, 3) * (metallicity - Fraction(1, 100)),
            min(Fraction(99, 100), Fraction(98, 100) - Fraction(100, 7) * (metallicity - Fraction(1, 1000))))
    return max(mu, x) * t_bgb


def turnoff_mass(z, z_form, metallicity, c):
    """The mass, in M☉, whose life on the main sequence is the time from z_form to z."""
    t = 1000 * TB.time_between(z, z_form, c)

    def slope(m):
        return (ms_lifetime(m * (1 + _STEP), metallicity) - ms_lifetime(m * (1 - _STEP), metallicity)) / (2 * m * _STEP)
    lo, hi = T.Real("0.1"), T.Real(100)
    near = T.bisect(lambda m: t - ms_lifetime(m, metallicity), lo, hi, 40)
    return T.newton(lambda m: ms_lifetime(m, metallicity) - t, slope, near)


def born(life, z, c):
    """The redshift `life` millions of years before z. Newton's steps from the model's answer; each integrates only from the last one."""
    def rate(x):
        return 1000 / ((1 + x) * T.sqrt(TB.e2(1 + x, c)) * c.h0_si * TB.GYR_S)
    x = T.Real(MS.born(float(life), float(z), MC.Cosmology(*(float(getattr(c, k)) for k in TB.FIELDS))))
    left = life - 1000 * TB.time_between(z, x, c)
    for _ in range(60):
        step = left / rate(x)
        to = x + step
        if abs(step) <= abs(to) * Fraction(1, 2 ** 200):
            return to
        if not to > z:
            to = (x + z) / 2
        left = left - I.tanh_sinh(rate, x, to)                      # less than 0 on the way back
        x = to
    raise ArithmeticError("born: no convergence")
