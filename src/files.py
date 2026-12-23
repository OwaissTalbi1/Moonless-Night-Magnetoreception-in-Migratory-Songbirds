"""
Where the files are, and how each script prints and checks its results.

    data/raw/       downloaded inputs (sky model, eye transmittance, ...)
    data/results/   the saved results behind the paper; no script changes them
    rerun/          what you get when you rerun a step yourself
    figures/        the figures
"""
import glob
import os
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW = os.path.join(ROOT, 'data', 'raw')
RESULTS = os.path.join(ROOT, 'data', 'results')
RERUN = os.path.join(ROOT, 'rerun')
FIGURES = os.path.join(ROOT, 'figures')
os.makedirs(RERUN, exist_ok=True)
os.makedirs(FIGURES, exist_ok=True)

# Inputs
SKY_BRIGHT = os.path.join(RAW, 'skytable.fits')
SKY_DARK = os.path.join(RAW, 'skytable_dark.fits')
EYE_MEDIA = os.path.join(RAW, 'supplementary_material_OMT_bird_2021.xlsx')
HUMAN_EYE = os.path.join(RAW, 'CIE_sle_photopic.csv')
CRY4A_ABSORBANCE = next(iter(glob.glob(os.path.join(RAW, '41586_2021_3618_MOESM3_ESM*.xlsx'))), None)  # see README

# Saved results, each named after the script that makes it
STEP1 = os.path.join(RESULTS, 'step1_photon_budget.npz')
STEP2 = os.path.join(RESULTS, 'step2_rate_search.npz')
STEP3 = os.path.join(RESULTS, 'step3_directional_response.csv')
CHECK_SETS = os.path.join(RESULTS, 'check_rate_sets.csv')


def STEP4(number):
    return os.path.join(RESULTS, f'step4_yield_map_set{number}.csv')


def rerun(saved_file):
    """Where a rerun writes its own version of a saved file."""
    return os.path.join(RERUN, os.path.basename(saved_file))


def read_csv(path):
    return np.genfromtxt(path, delimiter=',', names=True)


# ---- printing ----------------------------------------------------------------------------------
def title(text):
    print(f'\n{text}\n' + '-' * len(text))
    print(f'{"":<50}{"this run":>16}   {"paper"}')


def line(what, value, paper=''):
    print(f'{what:<50}{value:>16}   {paper}')


# ---- comparing with the saved results ------------------------------------------------------------
def difference(new, saved):
    """Largest relative difference between two sets of numbers."""
    new, saved = np.asarray(new, float), np.asarray(saved, float)
    if new.shape != saved.shape:
        return np.inf
    return float(np.max(np.abs(new - saved) / np.maximum(np.abs(saved), 1e-300)))


def verdict(diff):
    """Computers round differently, so anything below one part in a million counts as the same."""
    print(f'\n{"MATCHES" if diff < 1e-6 else "DIFFERS FROM"} the saved results '
          f'(largest relative difference {diff:.0e})')


def compare(saved_file, columns=None):
    """Compare a rerun with the saved results of the paper."""
    if saved_file.endswith('.npz'):
        new, saved = np.load(rerun(saved_file)), np.load(saved_file)
        columns = columns or saved.files
    else:
        new, saved = read_csv(rerun(saved_file)), read_csv(saved_file)
        columns = columns or saved.dtype.names
        if 'row' in columns:                           # put the rate sets in the same order
            new, saved = np.sort(new, order='row'), np.sort(saved, order='row')
    print(f'\nsaved in rerun/{os.path.basename(saved_file)}', end='')
    verdict(max(difference(new[c], saved[c]) for c in columns))
