"""
FIGURE 1: from the night sky to radical pairs in the retina

    A  light from the sky      ->  B  photons reaching the retina  \
                                                                     ->  E  photons absorbed by CRY4a
    C  absorbance of purified  ->  D  absorbance of CRY4a in the   /
       CRY4a                          retina

    python make_fig1.py      a few seconds; uses the saved results of step 1
"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch
from src.files import STEP1
from src.figure_style import save

plt.rcParams.update({'xtick.minor.size': 1.6, 'ytick.minor.size': 1.6})
DARK, BLUE, GOLD, NAVY = '#2B2B2B', '#4F7DAA', '#B8860B', '#34506E'

# Layout, in inches. The figure is drawn at its printed size (full page width).
WIDTH, HEIGHT = 7.0, 3.43
W, H = 1.45, 1.20                              # size of one panel
LEFT, MIDDLE, RIGHT = 0.45, 3.00, 5.40         # left edges of the three columns
TOP, BOTTOM, CENTRE = 2.15, 0.40, 1.275        # lower edges of the panels

data = np.load(STEP1)
low, high = data['band']
band = (data['lam'] >= low) & (data['lam'] <= high)
fig = plt.figure(figsize=(WIDTH, HEIGHT))


def panel(name, x, y, curve, colour, ylabel, note, headroom=1.55):
    ax = fig.add_axes([x / WIDTH, y / HEIGHT, W / WIDTH, H / HEIGHT])
    ax.plot(data['lam'][band], curve[band], color=colour)
    ax.fill_between(data['lam'][band], 0, curve[band], color=colour, alpha=0.15, lw=0)
    ax.set_xlim(low, high)
    ax.set_ylim(0, curve[band].max() * headroom)
    ax.set_xticks([350, 400, 450, 500])
    ax.minorticks_on()
    ax.set_xlabel('wavelength (nm)', labelpad=1)
    ax.set_ylabel(ylabel, labelpad=2)
    ax.text(0.04, 0.95, name, transform=ax.transAxes, fontsize=9, fontweight='bold', va='top')
    ax.text(0.96, 0.95, note, transform=ax.transAxes, ha='right', va='top', fontsize=7, color=colour, linespacing=1.15)


def arrow(x0, y0, x1, y1, label=None):
    fig.patches.append(FancyArrowPatch((x0 / WIDTH, y0 / HEIGHT), (x1 / WIDTH, y1 / HEIGHT),
                                       transform=fig.transFigure, arrowstyle='-|>', mutation_scale=9, lw=1.0, color='0.25'))
    if label:
        fig.text((x0 + x1) / 2 / WIDTH, (y0 - 0.05) / HEIGHT, label, fontsize=7, linespacing=1.15, ha='center', va='top')


panel('A', LEFT, TOP, data['L'] * 1e-9, DARK,
      r'$\mathit{L}$ ($10^{9}$ s$^{-1}$ m$^{-2}$' + '\n' + r'sr$^{-1}$ nm$^{-1}$)', 'moonless sky\nradiance')
panel('B', MIDDLE, TOP, data['Feye'] * 1e-5, BLUE, r'photons ($10^{5}$ s$^{-1}$ nm$^{-1}$)',
      'photons reaching the\nretina: ' + r'$%.1f\times10^{7}$ s$^{-1}$' % (data['F_ret'] / 1e7))
panel('C', LEFT, BOTTOM, data['A'], GOLD, r'$\mathit{A}_{\rm vitro}$', 'purified ErCRY4a\nabsorbance')
panel('D', MIDDLE, BOTTOM, data['Avivo'] * 1e6, NAVY, r'$\mathit{A}_{\rm vivo}$ ($10^{-6}$)', 'retinal CRY4a\nabsorbance')
panel('E', RIGHT, CENTRE, data['absorbed'], GOLD, r'photons absorbed (s$^{-1}$ nm$^{-1}$)',
      'photons absorbed\n by CRY4a: %.0f s$^{-1}$\n' % data['R_abs'] + r'$\mathit{R}_{\rm RP}$ = %.0f s$^{-1}$' % data['R_RP'],
      headroom=1.75)

arrow(LEFT + W + 0.06, TOP + 0.5 * H, MIDDLE - 0.36, TOP + 0.5 * H, 'through the eye\nto the retina')
arrow(LEFT + W + 0.06, BOTTOM + 0.5 * H, MIDDLE - 0.36, BOTTOM + 0.5 * H, 'scaled to the\nretinal density')
arrow(MIDDLE + W + 0.08, TOP + 0.45 * H, RIGHT - 0.42, CENTRE + 0.70 * H)
arrow(MIDDLE + W + 0.08, BOTTOM + 0.55 * H, RIGHT - 0.42, CENTRE + 0.30 * H)

print('\nFIGURE 1')
save(fig, 'Figure1')
