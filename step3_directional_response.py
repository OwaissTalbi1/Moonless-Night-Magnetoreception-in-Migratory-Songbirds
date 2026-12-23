"""
STEP 3: how strongly can the yield respond to the direction of Earth's field?
(Results, "Directional response"; Methods, "Yield over field directions")

For every rate set accepted in step 2, we compute the yield at 60 field directions, fit a smooth function,
and find the highest and lowest yield. Their difference, relative to the mean, is the directional response
Gamma. The set with the shortest detection time is the "best detectability" set used in the paper.

    python step3_directional_response.py --quick      4 rate sets, about 30 s
    python step3_directional_response.py              all 189, about 20 min
"""
import os
os.environ.setdefault('OMP_NUM_THREADS', '1')

import sys
import numpy as np
from src.files import STEP2, STEP3, rerun, compare, difference, verdict, read_csv, title, line
from src.spin_model import signalling_yield
from src.directions import computed_directions, fit_yield
from src.rate_sets import time_needed


def scan_directions(n=4000):
    """Directions at which the fitted yield is evaluated to find its highest and lowest value."""
    i = np.arange(n) + 0.5
    z, angle = 1 - i / n, np.pi * (1 + 5 ** 0.5) * i
    r = np.sqrt(1 - z ** 2)
    return np.c_[r * np.cos(angle), r * np.sin(angle), z]


COMPUTED, SCAN = computed_directions(60), scan_directions()
COLUMNS = ['row', 'chi2', 'kR', 'kF', 'rA', 'rB', 'mean_phi', 'Gamma_pct', 't_det_min', 'fit_residual_frac']


def response(rates):
    """Mean yield, directional response, detection time (min), and how far the fit is from the computed yields."""
    yields = np.array([signalling_yield(d, rates) for d in COMPUTED])
    fitted = fit_yield(COMPUTED, yields)
    scan = fitted(SCAN)
    mean, gamma = scan.mean(), np.ptp(scan) / scan.mean()
    error = np.abs(fitted(COMPUTED) - yields).max() / np.ptp(yields)
    return mean, gamma, time_needed(mean, gamma), error


if __name__ == '__main__':
    search = np.load(STEP2)
    rates, chi2 = search['jobs'], search['chi2']
    accepted = np.flatnonzero(chi2 <= chi2.min() + 9.49)

    if '--quick' in sys.argv:
        print('\nSTEP 3, quick check: 4 of the 189 accepted rate sets\n')
        print('            directional response')
        print('  set       this run        saved     detection time')
        saved, largest = read_csv(STEP3), 0
        for number in (806, 727, accepted[10], accepted[100]):
            mean, gamma, minutes, _ = response(rates[number])
            old = saved[saved['row'] == number][0]
            print(f'{number:5d}{100 * gamma:14.4f}%{old["Gamma_pct"]:12.4f}%{minutes:15.1f} min')
            largest = max(largest, difference([mean, 100 * gamma], [old['mean_phi'], old['Gamma_pct']]))
        verdict(largest)
        sys.exit()

    print(f'\nSTEP 3: {len(accepted)} accepted rate sets, 60 field directions each')
    table = []
    for n, number in enumerate(accepted, 1):
        mean, gamma, minutes, error = response(rates[number])
        table.append([number, chi2[number], *rates[number], mean, 100 * gamma, minutes, error])
        if n % 20 == 0 or n == len(accepted):
            print(f'  {n} of {len(accepted)} sets', flush=True)
    table = np.array(sorted(table, key=lambda r: r[8]))          # shortest detection time first
    np.savetxt(rerun(STEP3), table, delimiter=',', header=','.join(COLUMNS), comments='', fmt='%.8g')

    t = read_csv(rerun(STEP3))
    best, fit = t[0], t[t['chi2'].argmin()]
    title('STEP 3: response to field direction, over all accepted rate sets')
    line('Mean yield', f'{t["mean_phi"].min():.2f} to {t["mean_phi"].max():.2f}', '0.48 to 0.90')
    line('Directional response Gamma (%)', f'{t["Gamma_pct"].min():.3f} to {t["Gamma_pct"].max():.2f}', '0.083 to 0.23')
    line('Detection time (min)', f'{t["t_det_min"].min():.0f} to {t["t_det_min"].max():.0f}', '28 to 130')
    line('Best detectability: set number', int(best['row']), '806')
    line('  mean yield', f'{best["mean_phi"]:.3f}', '0.549')
    line('  Gamma (%)', f'{best["Gamma_pct"]:.2f}', '0.23')
    line('Best fit: set number', int(fit['row']), '727')
    line('  Gamma (%)', f'{fit["Gamma_pct"]:.2f}', '0.14')
    line('  detection takes longer by a factor of', f'{fit["t_det_min"] / best["t_det_min"]:.1f}', '1.8')
    compare(STEP3, ['row', 'chi2', 'mean_phi', 'Gamma_pct', 't_det_min'])
