"""
FIGURE 3: how long the bird must count, and how much CRY4a it would need

    A  signal compared with noise, as the bird counts for longer
    B  CRY4a density needed to tell two field directions apart within 5 min

The bird spends half of the time on each direction. It can tell them apart once the difference between the
two counts is as large as the noise on that difference.

    python make_fig3.py      a few seconds; uses the saved results of steps 1 to 4
"""
import numpy as np
from matplotlib.ticker import FixedLocator, FixedFormatter, NullFormatter
from src.files import title, line
from src.figure_style import RED, PURPLE, new_panel, letter, save
from src.directions import largest_change
from src.rate_sets import R_RP, best_detectability, time_needed, density_needed

MINUTES = 5                                                # the time limit in panel B
NOISE = {0: RED, 0.0002: '#2E8B57', 0.0005: '#D08A00', 0.0010: '#7A7A7A'}      # extra noise, and its colour
BLUE = '#1F6FB2'

s = best_detectability()
mean, gamma = s['mean'], s['gamma']
change = {angle: largest_change(s['fitted'], mean, angle)[0] for angle in (15, 5)}
print('\nFIGURE 3')

# ---- A: signal over noise against time ---------------------------------------------------------------------
fig, ax = new_panel()
minutes = np.logspace(0, 4, 600)
events = R_RP * mean * minutes * 60 / 2                    # signalling events in one count (Eq. 1)
ax.axvspan(1, MINUTES, color='0.92', zorder=0, lw=0)
for delta, colour, name, marker in ((gamma, RED, 'most different', 'o'), (change[15], BLUE, '15° apart', 's'),
                                    (change[5], PURPLE, '5° apart', 's')):
    ax.plot(minutes, delta * events / np.sqrt(2 * events), '-', color=colour, lw=1.2, zorder=3)
    t = time_needed(mean, delta)
    ax.text(t * 1.75 ** 2 * 0.8, 1.75, name, color=colour, fontsize=7, ha='right', va='center')
    ax.plot(t, 1, marker, color=colour, ms=4, markeredgecolor='white', markeredgewidth=0.7, zorder=5)
    ax.plot([t, t], [0, 1], ':', color=colour, lw=0.9, zorder=1)
    label = f'{t:.0f} min' if t < 120 else f'{t / 60:.1f} h' if t < 600 else f'{t / 60:.0f} h'
    ax.text(t * 1.12, 0.95, label, color=colour, fontsize=7, va='top', ha='left')
ax.axhline(1, color='black', ls='--', lw=0.9, zorder=2)
ax.text(np.sqrt(MINUTES), 1.25, f'< {MINUTES} min', color='0.4', fontsize=6.5, ha='center', va='center')
ax.set_xscale('log')
ax.set_xlim(1, 1e4)
ax.set_ylim(0, 2)
ax.set_yticks([0, 0.5, 1, 1.5, 2])
ax.set_xlabel('integration time (min)', labelpad=1)
ax.set_ylabel(r'$\Delta \mathit{n}\,/\,\mathit{\sigma}$', labelpad=1)
ax.minorticks_on()
letter(ax, 'A')
save(fig, 'Figure3A')

# ---- B: density needed against angular resolution ------------------------------------------------------------
# The largest change in yield, found at about 60 angles and interpolated in between
angles = np.unique(np.r_[np.logspace(np.log10(2), np.log10(90), 40), np.linspace(50, 90, 21), 15, 5, 90])
changes = np.array([largest_change(s['fitted'], mean, a, 5000, 36)[0] for a in angles])
fine = np.logspace(np.log10(2), np.log10(90), 1500)
delta = np.exp(np.interp(np.log(fine), np.log(angles), np.log(changes)))

fig, ax = new_panel()
finest = {}
for noise, colour in NOISE.items():
    # With extra noise, no density is enough once the change in yield falls to sqrt(2) times the noise
    possible = delta > np.sqrt(2) * noise * 1.0003
    ax.plot(fine[possible], density_needed(mean, delta[possible], MINUTES, noise), '-', color=colour,
            lw=1.2 if noise == 0 else 1.0, zorder=3, label='0' if noise == 0 else f'{100 * noise:.2f}%')
    if noise:
        finest[noise] = np.interp(np.sqrt(2) * noise, delta, fine)
        ax.axvline(finest[noise], color=colour, ls=':', lw=0.7, zorder=1)
for angle, d, offset, side in ((90, gamma, (7, -4), 'left'), (15, change[15], (0, -10), 'center'), (5, change[5], (5, -5), 'left')):
    density = density_needed(mean, d, MINUTES)
    ax.plot(angle, density, 'o', color=RED, ms=4.5, markeredgecolor='white', markeredgewidth=0.6, zorder=5)
    ax.annotate(f'{density:.1f}×' if density < 10 else f'{density:.0f}×', (angle, density), xytext=offset,
                textcoords='offset points', fontsize=7, color=RED, ha=side, va='top')
ax.axhline(1, color='gray', ls=':', lw=0.8)
ax.text(3.6, 1.12, 'reference density', fontsize=5.8, color='0.4', ha='center', va='bottom')
ax.set_xscale('log')
ax.set_yscale('log')
ax.set_xlim(100, 1.8)
ax.set_ylim(0.8, 1e4)
ax.xaxis.set_major_locator(FixedLocator([90, 45, 15, 5, 2]))
ax.xaxis.set_major_formatter(FixedFormatter(['90°', '45°', '15°', '5°', '2°']))
ax.xaxis.set_minor_formatter(NullFormatter())
ax.yaxis.set_major_locator(FixedLocator([1, 10, 100, 1000, 1e4]))
ax.yaxis.set_major_formatter(FixedFormatter(['1', '10', '100', '1000', r'$10^4$']))
ax.yaxis.set_minor_formatter(NullFormatter())
ax.set_xlabel(r'angular resolution $\mathit{\Delta}$', labelpad=1)
ax.set_ylabel(r'$\mathit{N}_{\rm ret}^{\rm req}\,/\,\mathit{N}_{\rm ret}^{\rm ref}$', labelpad=1)
ax.legend(title=r'noise $\mathit{\varepsilon}$', title_fontsize=6.5, fontsize=6.5, loc='lower right',
          bbox_to_anchor=(1.0, 0.07), frameon=False, handlelength=1.4, labelspacing=0.2, borderaxespad=0.3)
ax.minorticks_on()
letter(ax, 'B')
save(fig, 'Figure3B')

title('Time needed at the reference density')
line('To detect the field (min)', f'{time_needed(mean, gamma):.0f}', '28')
line('To tell apart directions 15 degrees apart (h)', f'{time_needed(mean, change[15]) / 60:.1f}', '6.7')
line('To tell apart directions 5 degrees apart (h)', f'{time_needed(mean, change[5]) / 60:.0f}', '59')
title('CRY4a density needed within 5 min (x reference)')
line('To detect the field', f'{density_needed(mean, gamma):.1f}', '5.5')
line('  with extra noise of 0.05%', f'{density_needed(mean, gamma, noise=0.0005):.1f}', '6.1')
line('  with extra noise of 0.10%', f'{density_needed(mean, gamma, noise=0.0010):.1f}', '9.1')
line('To tell apart directions 15 degrees apart', f'{density_needed(mean, change[15]):.0f}', '80')
line('To tell apart directions 5 degrees apart', f'{density_needed(mean, change[5]):.0f}', '703')
title('Limits set by extra noise, at any density')
line('Detection is impossible above a noise of (%)', f'{100 * gamma / np.sqrt(2):.2f}', '0.16')
for noise, paper in ((0.0002, '7'), (0.0005, '18'), (0.0010, '38')):
    line(f'Finest resolution with {100 * noise:.2f}% noise (degrees)', f'{finest[noise]:.0f}', paper)
