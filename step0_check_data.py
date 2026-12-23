"""
STEP 0: is everything here, and does it give the numbers in the paper?

First we check that no data file is missing or damaged. Every file has a fingerprint, a short code that
changes if anything in the file changes. Then we print the main numbers of the paper from the saved results.

    python step0_check_data.py      a few seconds
"""
import hashlib
import os
import sys
from src.files import ROOT, title, line

FINGERPRINTS = {
    'raw/CIE_sle_photopic.csv': '18e05375326533c02118ecf882ce73d3',
    'raw/skytable.fits': '67d559f9a54da5e3a116217c6cfd01fd',
    'raw/skytable_dark.fits': '3f93d66c0f03719c10407fa8b7cda433',
    'raw/supplementary_material_OMT_bird_2021.xlsx': '6580abacd1209379018cda05985d23ba',
    'results/check_rate_sets.csv': 'bda6c36ea5dd0b51502c25ea595cac35',
    'results/step1_photon_budget.npz': '4bc43645559fa0a2e0ce22506f894bb0',
    'results/step2_rate_search.npz': '6f244add72005867ee565be73d851585',
    'results/step3_directional_response.csv': 'dff5b222abafb7a97d856876a9a71393',
    'results/step4_yield_map_set727.csv': 'f75ed9a72a2ac9243d0262dd6f9795af',
    'results/step4_yield_map_set806.csv': 'a997ce1f9a2c9604c04ffb856ff61479',
}

print('\nSTEP 0: checking the data files')
all_good = True
for name, expected in FINGERPRINTS.items():
    path = os.path.join(ROOT, 'data', name)
    if not os.path.exists(path):
        state = 'MISSING'
    else:
        content = open(path, 'rb').read()
        if name.endswith('.csv'):
            content = content.replace(b'\r\n', b'\n')      # Windows may change the line endings
        state = 'ok' if hashlib.md5(content).hexdigest() == expected else 'CHANGED'
    all_good &= state == 'ok'
    print(f'  {state:<9}data/{name}')
if not all_good:
    sys.exit('\nSome files are missing or changed. Please download the repository again.')
print('All files are fine.')

from src.rate_sets import R_RP, best_fit, best_detectability, time_needed, density_needed
from src.directions import largest_change

best, fit = best_detectability(), best_fit()
title('The main numbers of the paper')
line('Radical pairs formed in one eye, per second', f'{R_RP:.0f}', '860')
line('Mean signalling yield', f'{best["mean"]:.3f}', '0.549')
line('Directional response Gamma (%)', f'{100 * best["gamma"]:.2f}', '0.23')
line('  the same for the best-fitting rates (%)', f'{100 * fit["gamma"]:.2f}', '0.14')
line('Time to detect the field (min)', f'{time_needed(best["mean"], best["gamma"]):.0f}', '28')
line('CRY4a density needed within 5 min (x reference)', '')
line('  to detect the field', f'{density_needed(best["mean"], best["gamma"]):.1f}', '5.5')
for angle, paper in ((15, '80'), (5, '703')):
    change = largest_change(best['fitted'], best['mean'], angle)[0]
    line(f'  to tell apart directions {angle} degrees apart', f'{density_needed(best["mean"], change):.0f}', paper)
