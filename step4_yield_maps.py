"""
STEP 4: a detailed map of the yield for the two rate sets shown in the paper  (Fig. 2B)

Step 3 used 60 field directions per rate set. Here we compute 450 for the best fit and the best detectability
set. This gives the maps in Fig. 2B, and shows that 60 directions were enough.

    python step4_yield_maps.py --quick      10 directions per set, a few seconds
    python step4_yield_maps.py              all 450, 1-2 min
"""
import os
os.environ.setdefault('OMP_NUM_THREADS', '1')

import sys
import numpy as np
from src.files import STEP3, STEP4, rerun, compare, difference, verdict, read_csv, title, line
from src.spin_model import signalling_yield
from src.directions import computed_directions
from src.rate_sets import best_fit, best_detectability

quick = '--quick' in sys.argv
directions = computed_directions(450)[:10 if quick else 450]
PAPER = {'Best fit': ('727', '0.14'), 'Best detectability': ('806', '0.23')}

if quick:
    print('\nSTEP 4, quick check: the first 10 of 450 field directions')
for name, s in (('Best fit', best_fit()), ('Best detectability', best_detectability())):
    yields = np.array([signalling_yield(d, s['rates']) for d in directions])
    if quick:
        print(f'\n{name}, set {s["number"]}', end='')
        verdict(difference(yields, read_csv(STEP4(s['number']))['phi_sig'][:10]))
        continue
    np.savetxt(rerun(STEP4(s['number'])), np.c_[directions, yields], delimiter=',',
               header='nx,ny,nz,phi_sig', comments='', fmt='%.12g')

    number, gamma = PAPER[name]
    table = read_csv(STEP3)
    gamma_60 = table['Gamma_pct'][table['row'] == s['number']][0]
    gamma_450 = 100 * np.ptp(yields) / yields.mean()
    title(f'STEP 4: {name.lower()}')
    line('Set number', s['number'], number)
    line('Directional response Gamma (%), 450 directions', f'{gamma_450:.4f}', gamma)
    line('  the same from 60 directions (step 3)', f'{gamma_60:.4f}', gamma)
    line('  difference between the two (%)', f'{100 * abs(gamma_450 / gamma_60 - 1):.1f}', 'within 1')
    compare(STEP4(s['number']))
