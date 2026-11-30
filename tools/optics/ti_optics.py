"""Optics of the titanium film at the glass interface (docs/VALIDATION.md §5.1).

Normal incidence from the glass (index n_glass) onto a metal with complex index n + ik:
    R = ((n - n_glass)^2 + k^2) / ((n + n_glass)^2 + k^2),      alpha = 4 pi k / lambda,
and the absorbed fraction is 1 - R (the film is opaque: 71.4 nm against a 9.7 nm absorption depth).
"""
import math


def fresnel_R(n: float, k: float, n_glass: float) -> float:
    return ((n - n_glass) ** 2 + k * k) / ((n + n_glass) ** 2 + k * k)


def absorption_coeff(k: float, wavelength: float) -> float:
    return 4 * math.pi * k / wavelength


def absorbed_fraction(n: float, k: float, n_glass: float) -> float:
    return 1 - fresnel_R(n, k, n_glass)


def nk_johnson_christy(wavelength_um: float) -> tuple:
    """n, k of Ti from Johnson & Christy (1974), linear interpolation in wavelength between the tabulated rows
    of Ti_Johnson_Christy_1974.csv (0.292-0.413 um). A tabulated wavelength returns its row unchanged."""
    import csv, os
    rows = [(float(r['wavelength_um']), float(r['n']), float(r['k'])) for r in csv.DictReader(
        (l for l in open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'Ti_Johnson_Christy_1974.csv'))
         if not l.startswith('#')))]
    for (w0, n0, k0), (w1, n1, k1) in zip(rows, rows[1:]):
        if w0 <= wavelength_um <= w1:
            if wavelength_um == w0: return n0, k0
            if wavelength_um == w1: return n1, k1
            f = (wavelength_um - w0) / (w1 - w0)
            return n0 + f * (n1 - n0), k0 + f * (k1 - k0)
    raise ValueError('wavelength %g um outside the tabulated range %g-%g um' % (wavelength_um, rows[0][0], rows[-1][0]))
