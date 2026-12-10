"""
plot_cascadia_timeseries.py
===========================
Plot tidal stress time series for three Cascadia LFE families
during the 2007 tremor episode (Jan 16 – Feb 7, 2007).

Usage (from repo root):
    python examples/03_cascadia/plot_cascadia_timeseries.py

Output: examples/03_cascadia/cascadia_timeseries_2007.png

The for_cascadia.py driver must have been run first to generate
cascadia_<fam>.dat files. Edit FAMILIES below to choose which to plot.
"""
import os
import numpy as np
import matplotlib.pyplot as plt
from datetime import date

# Script directory — output goes here regardless of where you run from
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

# ── Configuration ─────────────────────────────────────────────────────────────
# Edit these family IDs to any families present in your cascadia_*.dat output
FAMILIES  = [49, 10, 38]       # three representative SVI families
DAT_DIR   = SCRIPT_DIR         # directory containing cascadia_*.dat files

# Time axis: for_cascadia.py starts at 2003-01-01, dt=900s
START     = date(2003, 1, 1)
DT_DAYS   = 900 / 86400       # 15 min in days

# Tremor episode within data range (2003–2006)
EP_START  = date(2005, 9, 20)
EP_END    = date(2005, 9, 27)
i0 = int((EP_START - START).days / DT_DAYS)
i1 = int((EP_END   - START).days / DT_DAYS)

# ── Colors ────────────────────────────────────────────────────────────────────
COLS = ['#2166ac', '#d6604d', '#1a9641', '#762a83', '#555555', '#e6a817']

# ── Plot ──────────────────────────────────────────────────────────────────────
fig, axes = plt.subplots(len(FAMILIES), 1, figsize=(10, 3.5*len(FAMILIES)),
                         sharex=True)
if len(FAMILIES) == 1:
    axes = [axes]

t = np.arange(i1 - i0) * DT_DAYS   # days from episode start

col_names = ['EE', 'NN', 'NE', 'EZ', 'NZ', 'ZZ']

for ax, fam in zip(axes, FAMILIES):
    try:
        data = np.loadtxt(os.path.join(DAT_DIR, f'cascadia_{fam}.dat'), comments='#')
    except FileNotFoundError:
        ax.text(0.5, 0.5, f'cascadia_{fam}.dat not found\n'
                '(run for_cascadia.py first)',
                ha='center', va='center', transform=ax.transAxes, fontsize=10)
        ax.set_ylabel('Stress (Pa)')
        continue

    window = data[i0:i1, :]

    # Plot EE and NE (horizontal) and EZ (vertical shear) — most diagnostic
    for ci, (col, lw, label) in enumerate([(0, 1.0, 'EE'),
                                            (1, 1.0, 'NN'),
                                            (3, 1.2, 'EZ')]):
        ax.plot(t, window[:, col] / 1e3, color=COLS[ci], lw=lw, label=label)

    amp = np.std(window[:, 0]) / 1e3
    ax.set_ylabel('Stress (kPa)')
    ax.set_title(f'Family {fam}  —  std(EE) = {amp:.2f} kPa', fontsize=10, loc='left')
    ax.legend(loc='upper right', frameon=False, ncol=3, fontsize=9)
    ax.set_xlim(t[0], t[-1])
    ax.axhline(0, color='k', lw=0.4)
    ax.grid(True, axis='x', alpha=0.25)
    for sp in ['top', 'right']:
        ax.spines[sp].set_visible(False)

axes[-1].set_xlabel(f'Days from {EP_START}')
fig.suptitle('Tidally induced stress — Cascadia LFE families\n'
             f'{EP_START} – {EP_END}',
             fontsize=12, fontweight='bold')
plt.tight_layout()

out = os.path.join(SCRIPT_DIR, 'cascadia_timeseries_2007.png')
plt.savefig(out, dpi=150, bbox_inches='tight')
print(f'Saved {out}')
plt.show()
