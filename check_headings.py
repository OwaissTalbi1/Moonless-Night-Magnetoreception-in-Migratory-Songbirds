"""
CHECK: what if the bird can only compare directions by turning?  (Methods; numbers used in the Discussion)

The main results let the bird compare any two field directions. A bird in level flight cannot do that. As it
turns, the field keeps its inclination and moves around a circle, seen from the eye. We do not know how CRY4a
is oriented in the eye, so we try 6000 orientations and keep the best one for the bird.

    python check_headings.py      about a minute
"""
import numpy as np
from src.files import title, line
from src.spin_model import signalling_yield
from src.directions import hemisphere
from src.rate_sets import best_detectability, density_needed

INCLINATION = 68.85                 # degrees, where the thrushes were released (IGRF, May 2003)
HEADINGS = (180, 15, 5)             # degrees between the two headings; 180 means opposite headings


def field_during_turn(vertical, n=360):
    """Field directions seen by CRY4a while the bird turns full circle, given the vertical in its frame."""
    tilt = np.radians(90 - INCLINATION)
    e1 = np.cross(vertical, [1.0, 0, 0] if abs(vertical[0]) < 0.9 else [0, 1.0, 0])
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(vertical, e1)
    turn = np.linspace(0, 2 * np.pi, n, endpoint=False)[:, None]
    return np.cos(tilt) * vertical + np.sin(tilt) * (np.cos(turn) * e1 + np.sin(turn) * e2)


def heading_changes(s, orientations):
    """Largest relative change in yield between two headings: one row per orientation, one column per angle."""
    out = []
    for vertical in orientations:
        y = s['fitted'](field_during_turn(vertical))
        out.append([np.abs(np.roll(y, -angle) - y).max() for angle in HEADINGS])       # one heading per degree
    return np.array(out) / s['mean']


if __name__ == '__main__':
    s, orientations = best_detectability(), hemisphere(6000)
    changes = heading_changes(s, orientations)
    best = changes.max(axis=0)

    title('CHECK: a turning bird')
    for angle, change, paper, paper_density in zip(HEADINGS, best, ('0.15', '0.022', '0.0072'),
                                                   ('about 12', 'about 600', 'about 5400')):
        line(f'Headings {angle} degrees apart: change in yield (%)', f'{100 * change:.4f}', paper)
        line('  density needed within 5 min (x reference)', f'{density_needed(s["mean"], change):.0f}', paper_density)

    # The best orientation differs a little between the three cases. How much is lost by keeping one for all?
    extra = ((best / changes) ** 2).max(axis=1).min() - 1
    line('One orientation for all three: extra density (%)', f'{100 * extra:.0f}', 'less than 20')

    # The numbers above use the fitted yield. For opposite headings, repeat with the spin model itself.
    circle = field_during_turn(orientations[changes[:, 0].argmax()], n=120)
    y = np.array([signalling_yield(d, s['rates']) for d in circle])
    direct = np.abs(np.roll(y, 60) - y).max() / s['mean']
    line('Opposite headings, from the spin model (%)', f'{100 * direct:.4f}', 'same as the fit')
