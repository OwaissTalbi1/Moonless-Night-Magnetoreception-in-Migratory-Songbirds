"""
Field directions, and what we read from the yield over all of them.

The yield changes smoothly with the field direction. So we compute it at some directions, fit a smooth
function, and use the fit for every other direction. The fit is a polynomial of degree six in the
components of the direction. It has even powers in total, because the yield is the same for a field and its
opposite.
"""
import numpy as np

POWERS = [(a, b, 6 - a - b) for a in range(7) for b in range(7 - a)]


def terms(directions):
    """The terms x^a y^b z^c of the polynomial (a + b + c = 6) at each direction."""
    d = np.atleast_2d(directions)
    return np.stack([d[:, 0] ** a * d[:, 1] ** b * d[:, 2] ** c for a, b, c in POWERS], 1)


def fit_yield(directions, yields):
    """Fit the yields, and return a function that gives the yield in any direction."""
    c, *_ = np.linalg.lstsq(terms(directions), yields, rcond=None)
    return lambda d: terms(d) @ c


def computed_directions(n):
    """The n directions at which the spin model is run: a spiral over a hemisphere, plus the axes."""
    axes = np.array([[0, 0, 1], [1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0]], float)
    n = n - len(axes)
    z = (np.arange(n) + 0.5) / n
    angle = (np.arange(n) * np.pi * (3 - np.sqrt(5))) % (2 * np.pi)
    r = np.sqrt(1 - z * z)
    return np.vstack([np.c_[r * np.cos(angle), r * np.sin(angle), z], axes])


def hemisphere(n):
    """n evenly spread directions over a hemisphere, for scanning the fitted yield."""
    i = np.arange(n) + 0.5
    z, angle = i / n, np.pi * (1 + 5 ** 0.5) * i
    r = np.sqrt(1 - z ** 2)
    return np.c_[r * np.cos(angle), r * np.sin(angle), z]


def largest_change(fitted, mean, angle_deg, n=20000, turns=72):
    """
    delta(Delta): the largest relative change in yield between two field directions angle_deg apart.

    We take many directions, step angle_deg away from each one in many ways, and keep the largest change.
    Also returns the two directions where it happens.
    """
    u = hemisphere(n)
    u = np.r_[u, -u]
    side = np.cross(u, [0, 0, 1.0])
    side[np.linalg.norm(side, axis=1) < 1e-9] = [1, 0, 0]
    side /= np.linalg.norm(side, axis=1)[:, None]
    other_side = np.cross(u, side)
    yield_u, step = fitted(u), np.radians(angle_deg)
    best = (0.0, None, None)
    for t in np.linspace(0, np.pi, turns, endpoint=False):
        v = np.cos(step) * u + np.sin(step) * (np.cos(t) * side + np.sin(t) * other_side)
        change = np.abs(fitted(v) - yield_u)
        i = int(change.argmax())
        if change[i] > best[0]:
            best = (change[i], u[i], v[i])
    return best[0] / mean, best[1], best[2]
