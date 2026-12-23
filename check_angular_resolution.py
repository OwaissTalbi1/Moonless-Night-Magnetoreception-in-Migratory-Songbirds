"""
CHECK: is the smooth fit good enough for small angles?  (behind the 15 and 5 degree results, Fig. 3)

The angular-resolution numbers come from the fitted yield. Here we take the two field directions that gave
each number and compute their yields again with the spin model itself.

    python check_angular_resolution.py      a few seconds
"""
from src.files import title, line
from src.spin_model import signalling_yield
from src.directions import largest_change
from src.rate_sets import best_detectability

s = best_detectability()
title('CHECK: change in yield between two field directions (%)')
for angle, paper in ((90, '0.23 (most different)'), (15, '0.060'), (5, '0.020')):
    from_fit, u, v = largest_change(s['fitted'], s['mean'], angle)
    direct = abs(signalling_yield(u, s['rates']) - signalling_yield(v, s['rates'])) / s['mean']
    line(f'{angle} degrees apart, from the fit', f'{100 * from_fit:.4f}', paper)
    line(f'{angle} degrees apart, from the spin model', f'{100 * direct:.4f}', paper)
