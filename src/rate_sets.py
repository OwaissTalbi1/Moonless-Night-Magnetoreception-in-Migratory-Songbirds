"""
The two rate sets shown in the paper, and the detection formulas (Eqs. 3, 10 and 12).

    best fit             the set that fits the experiment best
    best detectability   the set whose directional signal is easiest to detect; all main results use it

This file only reads saved results. It does not run the spin model.
"""
import numpy as np
from scipy.optimize import minimize
from .files import STEP1, STEP2, STEP3, STEP4, read_csv
from .directions import fit_yield

R_RP = float(np.load(STEP1)['R_RP'])          # radical pairs formed per second in one eye (step 1)


def time_needed(mean, delta):
    """Minutes needed to tell two field directions apart, at the reference density (Eq. 3)."""
    return 4 / (R_RP * mean * delta ** 2) / 60


def density_needed(mean, delta, minutes=5.0, noise=0.0):
    """CRY4a density needed within the given time, relative to the reference density (Eqs. 10 and 12)."""
    return 4 / (R_RP * mean * minutes * 60 * (delta ** 2 - 2 * noise ** 2))


def _unit(theta, phi):
    return np.array([np.sin(theta) * np.cos(phi), np.sin(theta) * np.sin(phi), np.cos(theta)])


def _extreme(fitted, start, sign):
    """The direction of the highest (sign +1) or lowest (sign -1) fitted yield near a starting direction."""
    x0 = [np.arccos(np.clip(start[2], -1, 1)), np.arctan2(start[1], start[0])]
    best = minimize(lambda x: -sign * fitted(_unit(*x))[0], x0, method='Nelder-Mead',
                    options=dict(xatol=1e-7, fatol=1e-14))
    return _unit(*best.x)


def _load(number):
    table = read_csv(STEP3)
    t = table[table['row'] == number][0]
    m = read_csv(STEP4(number))
    directions, yields = np.c_[m['nx'], m['ny'], m['nz']], m['phi_sig']
    fitted, mean = fit_yield(directions, yields), yields.mean()
    highest = _extreme(fitted, directions[yields.argmax()], +1)
    lowest = _extreme(fitted, directions[yields.argmin()], -1)
    return dict(number=number,
                rates=np.load(STEP2)['jobs'][number],           # kR, kF, rA, rB
                chi2=t['chi2'],
                lifetime_ns=1e9 / (0.25 * t['kR'] + t['kF']),
                field_effect=np.load(STEP2)['curves'][number],  # the curve in Fig. 2A
                fitted=fitted, mean=mean,                       # yield in any direction, and its average
                highest=highest, lowest=lowest,                 # directions of highest and lowest yield
                gamma=(fitted(highest)[0] - fitted(lowest)[0]) / mean)      # directional response (Eq. 9)


def best_fit():
    table = read_csv(STEP3)
    return _load(int(table['row'][table['chi2'].argmin()]))


def best_detectability():
    table = read_csv(STEP3)
    return _load(int(table['row'][table['t_det_min'].argmin()]))
