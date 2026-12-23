"""The look shared by all figures: fonts, line widths and colours, at the printed size."""
import os
import matplotlib.pyplot as plt
from .files import FIGURES

plt.rcParams.update({
    'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Helvetica', 'Liberation Sans', 'Arimo', 'DejaVu Sans'],
    'mathtext.fontset': 'custom', 'mathtext.rm': 'sans', 'mathtext.it': 'sans:italic', 'mathtext.bf': 'sans:bold',
    'mathtext.default': 'regular', 'mathtext.cal': 'sans',
    'font.size': 7.5, 'axes.labelsize': 7.5, 'xtick.labelsize': 7, 'ytick.labelsize': 7, 'legend.fontsize': 7,
    'axes.linewidth': 0.8, 'lines.linewidth': 1.1,
    'xtick.direction': 'in', 'ytick.direction': 'in', 'xtick.top': True, 'ytick.right': True,
    'xtick.major.size': 3, 'ytick.major.size': 3, 'pdf.fonttype': 42})

RED, PURPLE = '#8E1B1B', '#4B3C8F'      # best detectability, best fit

# Figures 2 and 3: panels of 3.5 x 2.2 in, two side by side fill the page width
WIDTH, HEIGHT = 3.50, 2.20


def new_panel():
    fig = plt.figure(figsize=(WIDTH, HEIGHT))
    ax = fig.add_axes([0.50 / WIDTH, 0.36 / HEIGHT, 2.92 / WIDTH, 1.76 / HEIGHT])
    ax.minorticks_on()
    return fig, ax


def letter(ax, text):
    ax.text(0.03, 0.95, text, transform=ax.transAxes, fontsize=9, fontweight='bold', va='top')


def save(fig, name):
    fig.savefig(os.path.join(FIGURES, name + '.pdf'))
    fig.savefig(os.path.join(FIGURES, name + '.png'), dpi=600)
    plt.close(fig)
    print(f'saved figures/{name}.pdf and .png')
