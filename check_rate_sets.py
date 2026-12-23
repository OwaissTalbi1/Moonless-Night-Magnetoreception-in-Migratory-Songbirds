"""
CHECK: is the best detectability set also the best for small angles?  (Methods, "Yield over field directions")

We chose this set because it detects the field fastest. Here we repeat the angular-resolution calculation for
all 189 accepted rate sets, to see whether another one does better at 15 or 5 degrees.

    python check_rate_sets.py      about 20 min
"""
import os
os.environ.setdefault('OMP_NUM_THREADS', '1')

from multiprocessing import Pool
import numpy as np
from src.files import STEP2, STEP3, CHECK_SETS, rerun, compare, read_csv, title, line
from src.spin_model import signalling_yield
from src.directions import computed_directions, fit_yield, largest_change
from src.rate_sets import density_needed

ANGLES = (90, 15, 5)                # 90 degrees gives the most different directions
RATES = np.load(STEP2)['jobs']
COMPUTED = computed_directions(60)


def one_set(number):
    yields = np.array([signalling_yield(d, RATES[number]) for d in COMPUTED])
    fitted, mean = fit_yield(COMPUTED, yields), yields.mean()
    changes = [largest_change(fitted, mean, angle, n=4000, turns=36)[0] for angle in ANGLES]
    return [number, mean, *(100 * c for c in changes), *(density_needed(mean, c) for c in changes)]


if __name__ == '__main__':
    numbers = read_csv(STEP3)['row'].astype(int)
    print(f'\nChecking {len(numbers)} rate sets')
    table = []
    with Pool() as pool:
        for n, result in enumerate(pool.imap(one_set, numbers), 1):
            table.append(result)
            if n % 20 == 0 or n == len(numbers):
                print(f'  {n} of {len(numbers)} sets', flush=True)
    table = np.array(table)
    names = ['row', 'mean_phi', *(f'delta{a}_pct' for a in ANGLES), *(f'density{a}' for a in ANGLES)]
    np.savetxt(rerun(CHECK_SETS), table, delimiter=',', header=','.join(names), comments='', fmt='%.8g')

    title('CHECK: the best rate set for each task')
    for k, angle in enumerate(ANGLES):
        order = table[:, 5 + k].argsort()
        first, second = table[order[0]], table[order[1]]
        line('Most different directions' if angle == 90 else f'{angle} degrees apart', f'set {first[0]:.0f}', 'set 806')
        line('  density needed within 5 min (x reference)', f'{first[5 + k]:.1f}')
        line(f'  the next best, set {second[0]:.0f}', f'{second[5 + k]:.1f}')
    compare(CHECK_SETS)
