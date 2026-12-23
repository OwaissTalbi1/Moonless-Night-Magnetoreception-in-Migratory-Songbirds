"""
STEP 2: which reaction rates agree with the experiment?  (Fig. 2A; Methods, "Constraining the rates")

The spin model has four rates that have not been measured. We try many combinations and compare each with
two experiments on the purified protein: how long the radical pair lives, and how a magnetic field changes
its yield (Xu et al. 2021, Fig. 2a).

    python step2_rate_search.py --quick      the first 12 rate sets, under a minute
    python step2_rate_search.py              all 910, about 15-30 min
"""
import os
os.environ['OMP_NUM_THREADS'] = os.environ['OPENBLAS_NUM_THREADS'] = os.environ['MKL_NUM_THREADS'] = '1'

import multiprocessing as mp
import sys
import time
import numpy as np
import qutip as qt
from scipy.sparse.linalg import splu
from scipy.stats import qmc
from src.files import STEP2, rerun, compare, difference, verdict, title, line
from src.spin_model import GAMMA_E, A_N5, A_N10, A_NE1

# ---- The experiment ----------------------------------------------------------------------------------
# Change in radical yield (%) at six fields, read from Fig. 2a of Xu et al. (wild type, pH 8)
FIELDS_mT = np.array([0, 3.75, 7.5, 11.25, 18.75, 26.25, 30])            # 0 is the reference
MEASURED = np.array([-3.33, -5.7, -6, -7.7, -8.5, -7.556])
MEASURED_ERROR = 1.6
# A set is accepted if its chi^2 is within 9.49 of the best one (95% confidence, four fitted rates)
CHI2_MARGIN = 9.49

# ---- The rates we try ----------------------------------------------------------------------------------
# The protein has two radical pairs, C and D, that exchange quickly. Each has a recombination rate (r) and a
# signalling rate (f). f_C is the fraction of time spent as C. r_A and r_B are the spin relaxation rates.
RANGES = [                          # low, high, spread evenly on a log scale?
    ('k_Cr', 3.0e6, 4.0e7, True),
    ('k_Cf', 1.0e5, 2.0e7, True),
    ('k_Df', 1.0e5, 5.0e7, True),
    ('f_C', 0.01, 0.40, False),
    ('r_A', 5.0e5, 5.0e6, True),
    ('r_B', 5.0e5, 5.0e6, True)]
K_DR = 3.4e5                        # s^-1, fixed to the value of Xu et al. (Table S3)
LIFETIME_NS = (30.0, 300.0)         # both pairs must live this long


def rate_sets():
    """Sample the ranges evenly, keep the sets with the right lifetimes, and merge the near-identical ones."""
    sample = qmc.Sobol(d=len(RANGES), scramble=True, seed=2026).random_base2(m=20)       # about a million
    P = np.empty_like(sample)
    for k, (_, low, high, log) in enumerate(RANGES):
        u = sample[:, k]
        P[:, k] = 10 ** (np.log10(low) + u * np.log10(high / low)) if log else low + u * (high - low)
    k_Cr, k_Cf, k_Df, f_C, r_A, r_B = P.T

    slowest, fastest = 1e9 / LIFETIME_NS[1], 1e9 / LIFETIME_NS[0]
    decay_C, decay_D = 0.25 * k_Cr + k_Cf, 0.25 * K_DR + k_Df
    ok = (decay_C >= slowest) & (decay_C <= fastest) & (decay_D >= slowest) & (decay_D <= fastest)

    # The spins see only the averages over the two pairs (Eq. 18)
    k_r = f_C * k_Cr + (1 - f_C) * K_DR
    k_f = f_C * k_Cf + (1 - f_C) * k_Df
    P, k_r, k_f, r_A, r_B = P[ok], k_r[ok], k_f[ok], r_A[ok], r_B[ok]

    # Keep one set per cell, with four cells per factor of ten in each rate
    cell = np.column_stack([np.floor(np.log10(r) * 4).astype(np.int64) for r in (k_r, k_f, r_A, r_B)])
    first = np.sort(np.unique(cell, axis=0, return_index=True)[1])
    return np.column_stack([k_r, k_f, r_A, r_B])[first], P[first]


class ProteinInSolution:
    """
    The spin model for freely tumbling protein.

    Tumbling averages out the directional parts of the couplings, so only their mean (a third of the trace)
    is left. The total spin along the field is then conserved, and we need only part of the equations.
    """

    def __init__(self):
        dims = [2, 2, 3, 3, 3]
        n = int(np.prod(dims))
        half = [qt.sigmax() / 2, qt.sigmay() / 2, qt.sigmaz() / 2]
        one = [qt.jmat(1, k) for k in 'xyz']

        def in_full_space(operator, spin):
            return qt.tensor(*[operator if i == spin else qt.qeye(d) for i, d in enumerate(dims)])

        S_A = [in_full_space(o, 0) for o in half]
        S_B = [in_full_space(o, 1) for o in half]
        identity = qt.tensor(*[qt.qeye(d) for d in dims])
        singlet = 0.25 * identity - sum(a * b for a, b in zip(S_A, S_B))

        hyperfine = 0
        for spin, S, tensor in ((2, S_A, A_N5), (3, S_A, A_N10), (4, S_B, A_NE1)):
            strength = GAMMA_E * 1e-3 * np.trace(tensor) / 3
            hyperfine += strength * sum(s * in_full_space(o, spin) for s, o in zip(S, one))
        field = -GAMMA_E * (S_A[2] + S_B[2])              # per tesla

        def commutator(H):
            return 1j * (qt.spre(H) - qt.spost(H))

        everything = qt.spre(identity)
        parts = dict(
            hyperfine=commutator(hyperfine),
            field=commutator(field),
            recombination=0.5 * (qt.spre(singlet) + qt.spost(singlet)),
            signalling=everything,
            relaxation_A=0.75 * everything - sum(qt.sprepost(s, s) for s in S_A),
            relaxation_B=0.75 * everything - sum(qt.sprepost(s, s) for s in S_B))

        # Keep the equations with the same total spin on both sides of the density matrix
        spin = np.zeros(1)
        for d in dims:
            spin = (spin[:, None] + (np.array([0.5, -0.5]) if d == 2 else np.array([1.0, 0.0, -1.0]))).ravel()
        row, col = np.arange(n * n) % n, np.arange(n * n) // n
        keep = np.flatnonzero(np.isclose(spin[row], spin[col]))
        for name, part in parts.items():
            full = part.to('CSR').data_as('csr_matrix').tocsr()
            setattr(self, name, full[keep, :].tocsc()[:, keep].tocsc())
        start = singlet / 27                              # singlet pairs, 27 states of the three nitrogens
        self.start = qt.operator_to_vector(start).full().ravel()[keep]
        self.diagonal = np.flatnonzero(row[keep] == col[keep])

    def field_effect(self, rates):
        """Change in yield (%) at each field, and the yields themselves."""
        k_r, k_f, r_A, r_B = rates
        without_field = (self.hyperfine + k_r * self.recombination + k_f * self.signalling
                         + r_A * self.relaxation_A + r_B * self.relaxation_B)
        yields = np.empty(len(FIELDS_mT))
        for i, B in enumerate(FIELDS_mT * 1e-3):
            x = splu(without_field + B * self.field, permc_spec='MMD_AT_PLUS_A').solve(self.start)
            yields[i] = k_f * np.sum(x[self.diagonal]).real
        return (yields / yields[0] - 1) * 100, yields


def solve(number):
    return number, *MODEL.field_effect(SETS[number])


def solve_all():
    """Solve every rate set, using all processor cores. Progress is saved, so you can stop and continue."""
    progress = rerun('step2_progress.npz')
    shape = (len(SETS), len(FIELDS_mT))
    curves, yields, done = np.full(shape, np.nan), np.full(shape, np.nan), np.zeros(len(SETS), bool)
    if os.path.exists(progress):
        saved = np.load(progress)
        curves, yields, done = saved['curves'], saved['yields'], saved['done']
        print(f'continuing: {done.sum()} sets were already done')
    left, started = np.flatnonzero(~done), time.time()
    with mp.get_context('fork').Pool() as pool:
        for n, (i, curve, y) in enumerate(pool.imap_unordered(solve, left, chunksize=4), 1):
            curves[i], yields[i], done[i] = curve, y, True
            if n % 100 == 0 or n == len(left):
                np.savez(progress, curves=curves, yields=yields, done=done)
                minutes = (time.time() - started) / 60
                print(f'  {done.sum()} of {len(SETS)} sets, about {minutes / n * (len(left) - n):.0f} min left', flush=True)
    return curves, yields


if __name__ == '__main__':
    MODEL = ProteinInSolution()
    SETS, SAMPLED = rate_sets()

    if '--quick' in sys.argv:
        print('\nSTEP 2, quick check: the first 12 rate sets')
        print(f'{len(SETS)} rate sets sampled  (paper: 910)\n')
        print('            change in yield at 30 mT')
        print('  set       this run        saved')
        saved = np.load(STEP2)
        largest = difference(SETS, saved['jobs'])
        for i in range(12):
            curve, yields = MODEL.field_effect(SETS[i])
            print(f'{i:5d}{curve[-1]:14.3f}%{saved["curves"][i][-1]:12.3f}%')
            largest = max(largest, difference(yields, saved['phis'][i]), difference(curve[1:], saved['curves'][i][1:]))
        verdict(largest)
        sys.exit()

    print(f'\nSTEP 2: solving {len(SETS)} rate sets at {len(FIELDS_mT)} fields')
    curves, yields = solve_all()
    chi2 = (((curves[:, 1:] - MEASURED) / MEASURED_ERROR) ** 2).sum(axis=1)
    accepted = chi2 <= chi2.min() + CHI2_MARGIN
    best = int(chi2.argmin())

    title('STEP 2: reaction rates that agree with the experiment')
    line('Rate sets tried', len(SETS), '910')
    line('Rate sets accepted', accepted.sum(), '189')
    line('Best fit: set number', best, '727')
    line('  chi^2', f'{chi2[best]:.2f}', '4.62')
    for name, value, paper in zip(('k_r', 'k_f', 'r_A', 'r_B'), SETS[best], ('2.67e6', '3.10e6', '1.19e6', '7.36e5')):
        line(f'  {name} (per second)', f'{value:.2e}', paper)
    line('  lifetime (ns)', f'{1e9 / (0.25 * SETS[best][0] + SETS[best][1]):.0f}', '266')

    np.savez(rerun(STEP2), jobs=SETS, params=SAMPLED, pnames=np.array([r[0] for r in RANGES]), k_Dr=K_DR,
             curves=curves, phis=yields, chi2=chi2, fields_mT=FIELDS_mT, fit_idx=np.arange(1, 7),
             targets=MEASURED, sigma=MEASURED_ERROR)
    compare(STEP2, ['jobs', 'curves', 'phis', 'chi2'])
