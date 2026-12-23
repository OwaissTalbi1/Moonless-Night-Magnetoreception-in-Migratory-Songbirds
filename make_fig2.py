"""
FIGURE 2: the two rate sets

    A  they agree with the measured magnetic-field effect
    B  how their yield changes with the direction of Earth's field

    python make_fig2.py      a few seconds; uses the saved results of steps 2 to 4
"""
import numpy as np
import matplotlib.pyplot as plt
from src.files import STEP2, title, line
from src.figure_style import WIDTH, HEIGHT, RED, PURPLE, new_panel, letter, save
from src.rate_sets import best_fit, best_detectability

SETS = ((best_fit(), 'best fit', PURPLE), (best_detectability(), 'best detectability', RED))
search = np.load(STEP2)
print('\nFIGURE 2')

# ---- A: change in yield against field strength ---------------------------------------------------------
fig, ax = new_panel()
ax.axhline(0, color='gray', ls=':', lw=0.8, zorder=1)
for s, name, colour in SETS:
    ax.plot(search['fields_mT'], s['field_effect'], '-', color=colour, zorder=3, label=name)
ax.errorbar(search['fields_mT'][1:], search['targets'], yerr=search['sigma'], fmt='o', color='black', ms=3.5,
            markerfacecolor='white', markeredgewidth=0.8, capsize=2.0, elinewidth=0.8, zorder=5, label='experiment')
ax.set_xlabel('magnetic field (mT)', labelpad=1)
ax.set_ylabel('magnetic field effect (%)', labelpad=1)
ax.set_xlim(-1.5, 31.5)
ax.set_ylim(-10.5, 3.2)
ax.set_yticks([-10, -8, -6, -4, -2, 0, 2])
ax.legend(loc='upper right', frameon=True, framealpha=1, edgecolor='none', handlelength=1.4,
          borderaxespad=0.3, labelspacing=0.25)
letter(ax, 'A')
save(fig, 'Figure2A')

# ---- B: maps of the yield over all field directions ------------------------------------------------------
# Centre: field perpendicular to the flavin ring. Rim: field in the plane of the ring.
# Both maps share one colour scale, so the paler one responds less.
theta, phi = np.radians(np.linspace(0, 90, 91)), np.radians(np.linspace(0, 360, 361))
THETA, PHI = np.meshgrid(theta, phi)
directions = np.c_[(np.sin(THETA) * np.cos(PHI)).ravel(), (np.sin(THETA) * np.sin(PHI)).ravel(), np.cos(THETA).ravel()]
maps = [((s['fitted'](directions) / s['mean'] - 1) * 100).reshape(THETA.shape) for s, _, _ in SETS]
limit = max(np.abs(m).max() for m in maps)

fig = plt.figure(figsize=(WIDTH, HEIGHT))
SIZE, Y = 1.28, 0.26                         # inches
for m, (s, name, colour), x in zip(maps, SETS, (0.10, 1.50)):
    ax = fig.add_axes([x / WIDTH, Y / HEIGHT, SIZE / WIDTH, SIZE / HEIGHT], projection='polar')
    mesh = ax.pcolormesh(PHI, np.degrees(THETA), m, cmap='RdBu_r', vmin=-limit, vmax=limit,
                         shading='gouraud', rasterized=True)
    for d, marker in ((s['highest'], '^'), (s['lowest'], 'v')):
        d = d if d[2] >= 0 else -d           # a field and its opposite give the same yield
        t, p = np.degrees(np.arccos(np.clip(d[2], -1, 1))), np.arctan2(d[1], d[0])
        for angle in ([p, p + np.pi] if t > 85 else [p]):          # on the rim, mark both ends
            ax.plot(angle, min(t, 89.0), marker, ms=4, mfc='white', mec='black', mew=0.7, zorder=5, clip_on=False)
    ax.set_ylim(0, 90)
    ax.set_yticks([30, 60, 90])
    ax.set_yticklabels([])
    ax.set_xticks(np.radians([0, 90]))
    ax.set_xticklabels(['$x$', '$y$'], fontsize=7)
    ax.tick_params(pad=0)
    ax.grid(color='0.6', lw=0.4, alpha=0.6)
    middle = (x + SIZE / 2) / WIDTH
    fig.text(middle, (Y + SIZE + 0.36) / HEIGHT, name, color=colour, fontsize=7, ha='center')
    fig.text(middle, (Y + SIZE + 0.22) / HEIGHT, r'$\mathit{\Gamma}$ = ' + f"{100 * s['gamma']:.2f}%",
             color=colour, fontsize=7, ha='center')
bar = fig.colorbar(mesh, cax=fig.add_axes([2.98 / WIDTH, 0.38 / HEIGHT, 0.07 / WIDTH, 1.20 / HEIGHT]),
                   ticks=[-0.10, -0.05, 0, 0.05, 0.10])
bar.ax.tick_params(labelsize=6, length=2, width=0.6)
bar.set_label(r'$\mathit{\Phi}_{\rm sig}\,/\,\langle\mathit{\Phi}_{\rm sig}\rangle-1$ (%)', fontsize=6.5, labelpad=1)
bar.outline.set_linewidth(0.6)
fig.text(0.04, 0.97, 'B', fontsize=9, fontweight='bold', va='top')
save(fig, 'Figure2B')

title('The two rate sets')
PAPER = (('4.62', '266', '0.14', '29'), ('10.29', '216', '0.23', '23'))
for (s, name, _), (chi2, lifetime, gamma, angle) in zip(SETS, PAPER):
    line(f'{name.capitalize()}: chi^2', f'{s["chi2"]:.2f}', chi2)
    line('  lifetime (ns)', f'{s["lifetime_ns"]:.0f}', lifetime)
    line('  directional response Gamma (%)', f'{100 * s["gamma"]:.2f}', gamma)
    line('  lowest yield: degrees from the ring normal', f'{np.degrees(np.arccos(abs(s["lowest"][2]))):.0f}', f'about {angle}')
