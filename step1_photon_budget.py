"""
STEP 1: how many radical pairs form in one eye each second?  (Fig. 1, Table 1)

We follow the light from the night sky into the eye, through the lens and other clear parts, to CRY4a in
the retina. The last number, R_RP, is what every later step builds on.

    python step1_photon_budget.py        a few seconds
"""
import numpy as np
import openpyxl
from astropy.io import fits
from src.files import (SKY_BRIGHT, SKY_DARK, EYE_MEDIA, HUMAN_EYE, CRY4A_ABSORBANCE, STEP1,
                       rerun, compare, title, line)

AVOGADRO = 6.02214076e23
WAVELENGTHS = (350.0, 500.0)      # nm, the range we integrate over
SOLID_ANGLE = np.pi               # sr, effective solid angle of the sky for a flat pupil (Eq. 13)
PUPIL_DIAMETER = 4e-3             # m, hermit thrush (McNeil 2005)
CRY4A_MASS = 180e-9               # g per retina, chicken (Watari 2012)
CRY4A_MOLAR_MASS = 61e3           # g/mol (Watari 2012)
RETINA_AREA = 197.5e-6            # m^2, chick
SAMPLE_CONCENTRATION = 30e-6      # mol/L, the purified protein in Xu et al. 2021
SAMPLE_PATH = 0.010               # m, light path through that sample
PAIRS_PER_PHOTON = 0.78 * 0.77    # absorbed photons that give a radical pair (Timmer 2023)

# ---- 1. The night sky ----------------------------------------------------------------------------
PER_STERADIAN = 206264.806 ** 2   # the sky model gives light per square arcsecond


def read_sky(path):
    with fits.open(path) as f:
        wavelength, light = (np.asarray(f[1].data[k], float) for k in ('lam', 'flux'))
    return wavelength, light * PER_STERADIAN * 1e-3      # photons s^-1 m^-2 sr^-1 nm^-1


wavelength, L = read_sky(SKY_BRIGHT)
wavelength_dark, L_dark = read_sky(SKY_DARK)
L_dark = np.interp(wavelength, wavelength_dark, L_dark)

# The same sky in lux, to compare with light levels measured outdoors. Lux is defined through the human
# eye, so we need its sensitivity here. It is not used anywhere else.
human_eye = np.loadtxt(HUMAN_EYE, delimiter=',')
V = np.interp(wavelength, human_eye[:, 0], human_eye[:, 1], left=0, right=0)
photon_energy = 6.62607015e-34 * 2.99792458e8 / (wavelength * 1e-9)      # J


def lux(sky):
    return 683 * SOLID_ANGLE * np.trapezoid(sky * photon_energy * V, wavelength)


# ---- 2. Photons that reach the retina (Eq. 4) ------------------------------------------------------
sheet = openpyxl.load_workbook(EYE_MEDIA, data_only=True)['eye']
column = [c.value for c in sheet[1]].index('Turdus philomelos') + 1      # song thrush (Olsson 2021)
points = [(sheet.cell(r, 1).value, sheet.cell(r, column).value) for r in range(1, sheet.max_row + 1)]
points = np.array([p for p in points if all(isinstance(v, (int, float)) for v in p)], float)
T = np.interp(wavelength, points[:, 0], points[:, 1])                    # fraction that gets through

pupil_area = np.pi * (PUPIL_DIAMETER / 2) ** 2
at_retina = L * SOLID_ANGLE * pupil_area * T                             # photons s^-1 nm^-1

# ---- 3. Photons that CRY4a absorbs (Eqs. 5-7) -------------------------------------------------------
if CRY4A_ABSORBANCE:              # the original file of Xu et al., if you downloaded it (see README)
    sheet = openpyxl.load_workbook(CRY4A_ABSORBANCE, data_only=True)['Fig1d']
    points = [(sheet.cell(r, 1).value, sheet.cell(r, 2).value) for r in range(2, sheet.max_row + 1)]
    points = np.array(sorted(p for p in points if all(isinstance(v, (int, float)) for v in p)), float)
    A_vitro = np.clip(np.interp(wavelength, points[:, 0], points[:, 1]), 0.0, None)
else:                             # otherwise the same curve, stored with our results
    A_vitro = np.load(STEP1)['A']

per_molecule = A_vitro / (AVOGADRO * SAMPLE_CONCENTRATION * 1e3 * SAMPLE_PATH)       # m^2
molecules = CRY4A_MASS / CRY4A_MOLAR_MASS * AVOGADRO
A_vivo = per_molecule * molecules / RETINA_AREA
fraction_absorbed = -np.expm1(-A_vivo * np.log(10.0))                    # 1 - 10^(-A_vivo)
absorbed = at_retina * fraction_absorbed                                 # photons s^-1 nm^-1

# ---- 4. Add up over wavelength, and turn photons into radical pairs (Eq. 8) --------------------------
band = (wavelength >= WAVELENGTHS[0]) & (wavelength <= WAVELENGTHS[1])


def total(y):
    return np.trapezoid(y[band], wavelength[band])


photons_at_retina = total(at_retina)
photons_absorbed = total(absorbed)
R_RP = PAIRS_PER_PHOTON * photons_absorbed

title('STEP 1: from the night sky to radical pairs, in one eye')
line('Brightness of the sky (lux)', f'{lux(L):.4f}', '0.0018')
line('CRY4a in the retina (ng per mm^2)', f'{CRY4A_MASS * 1e9 / (RETINA_AREA * 1e6):.2f}', '0.91')
line('Highest absorbance of retinal CRY4a', f'{A_vivo[band].max():.1e}', '1.7e-5')
line('Photons reaching the retina, per second', f'{photons_at_retina:.1e}', '5.1e7')
line('Photons absorbed by CRY4a, per second', f'{photons_absorbed:.0f}', '1430')
line('Radical pairs formed, per second (R_RP)', f'{R_RP:.0f}', '860')
line('Photons reaching the retina per radical pair', f'{photons_at_retina / R_RP:,.0f}', 'about 60,000')

# ---- 5. A darker night (Discussion) ------------------------------------------------------------------
line('A darker sky (lux)', f'{lux(L_dark):.4f}', '0.0009')
line('  raises the required density by a factor of', f'{photons_absorbed / total(absorbed * L_dark / L):.2f}', '1.9')

# ---- 6. Oil droplets (Discussion) --------------------------------------------------------------------
# In cones, a coloured oil droplet filters the light before it reaches the outer segment. We leave this out
# of the main result. Here we estimate how much it would raise the required density.
# Values: Rotov 2022. Shape of the filter: Hart & Vorobyev 2005.
CUTOFF = {'dorsal': 404.0, 'temporal': 415.2, 'ventral': 431.2, 'nasal': 457.6}      # nm, pale droplets
DOUBLE_CONES = {'dorsal': (23250, 19376), 'temporal': (19289, 7634),                 # per mm^2, central and
                'ventral': (12412, 5628), 'nasal': (16059, 12433)}                   # peripheral retina
CUTOFF_RED = 565.0                                                                   # nm, red droplet
RED_CONES_PER_DOUBLE_CONE = 0.149


def droplet(cutoff, a, b):
    """Fraction of light that a droplet lets through."""
    slope = 2.89 * 0.5 / (a * cutoff + b - cutoff)
    return np.exp(-np.exp(-slope * (wavelength - cutoff) + 1.08))


cones = {q: np.mean(DOUBLE_CONES[q]) for q in CUTOFF}
pale = sum(cones[q] * droplet(CUTOFF[q], 0.96, 33.57) for q in CUTOFF) / sum(cones.values())
red = droplet(CUTOFF_RED, 0.99, 28.65)
# A double cone has two members. Only the principal one has a droplet.
shared = (pale + 1.0 + RED_CONES_PER_DOUBLE_CONE * red) / (2 + RED_CONES_PER_DOUBLE_CONE)
line('Oil droplets raise the required density by', '')
line('  if CRY4a is shared equally among the cones', f'{photons_absorbed / total(absorbed * shared):.2f}', '1.5')
line('  if it is all behind the pale droplets', f'{photons_absorbed / total(absorbed * pale):.2f}', '2.4')

np.savez(rerun(STEP1), lam=wavelength, L=L, T=T, A=A_vitro, Avivo=A_vivo, Feye=at_retina, fabs=fraction_absorbed,
         absorbed=absorbed, R_RP=R_RP, PHI_RP=PAIRS_PER_PHOTON, band=np.array(WAVELENGTHS),
         F_ret=photons_at_retina, R_abs=photons_absorbed)
compare(STEP1)
