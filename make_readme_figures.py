"""
make_readme_figures.py
======================
Generates the figures used in the README.
Run once from the repo root after setting up the conda environment:

    python make_readme_figures.py

Outputs (saved to docs/images/):
    tidal_stress_example.png   — 30-day tidal stress time series (Hawaii)
    boussinesq_schematic.png   — Boussinesq half-space schematic
    greens_function.png        — depth Green's function vs distance
"""
import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyArrowPatch

os.makedirs('docs/images', exist_ok=True)

plt.rcParams.update({
    'font.family':  'sans-serif',
    'font.size':    11,
    'axes.spines.top':   False,
    'axes.spines.right': False,
})
BLUE   = '#2166ac'
ORANGE = '#d6604d'
GREEN  = '#1a9641'
PURPLE = '#762a83'

# ─────────────────────────────────────────────────────────────────────────────
# Figure 1: Tidal stress time series
# ─────────────────────────────────────────────────────────────────────────────
print('Making tidal_stress_example.png ...')

out_file = 'tides_for_aaron_hawaii_24_python.txt'
if os.path.exists(out_file):
    data = np.loadtxt(out_file, delimiter=',', comments='#', max_rows=2880)
    t = np.arange(len(data)) * 900 / 86400
    EE, NN, ZZ, EN, EZ, NZ = data.T
else:
    t  = np.linspace(0, 30, 2880)
    om_m2 = 2*np.pi/0.5175; om_k1 = 2*np.pi/0.9973; om_s2 = 2*np.pi/0.5
    EE =  800*np.sin(om_m2*t) + 300*np.sin(om_k1*t) + 200*np.sin(om_s2*t)
    NN = 1200*np.sin(om_m2*t+0.3) + 400*np.sin(om_k1*t+0.3)
    EZ =  -60*np.sin(om_m2*t+1.1) -  20*np.sin(om_k1*t+0.8)
    NZ = -120*np.sin(om_m2*t+0.9) -  40*np.sin(om_k1*t+0.6)
    ZZ =  -80*np.sin(om_m2*t+0.5) -  30*np.sin(om_k1*t+0.4)
    EN =  150*np.sin(om_m2*t+0.7) +  50*np.sin(om_k1*t+0.5)

fig, axes = plt.subplots(3, 1, figsize=(10, 7), sharex=True)
fig.suptitle('Tidal stress tensor — Hawaii (19.8°N, 155.5°W, 23.8 km depth)',
             fontsize=13, fontweight='bold', y=0.98)

axes[0].plot(t, EE, color=BLUE,   lw=0.8, label='EE')
axes[0].plot(t, NN, color=ORANGE, lw=0.8, label='NN')
axes[0].set_ylabel('Stress (Pa)')
axes[0].legend(loc='upper right', frameon=False, ncol=2)
axes[0].set_title('Horizontal normal stress', fontsize=10, loc='left')
axes[0].grid(True, axis='x', alpha=0.3)

axes[1].plot(t, EZ, color=GREEN,  lw=0.8, label='EZ')
axes[1].plot(t, NZ, color=PURPLE, lw=0.8, label='NZ')
axes[1].set_ylabel('Stress (Pa)')
axes[1].legend(loc='upper right', frameon=False, ncol=2)
axes[1].set_title('Vertical shear stress', fontsize=10, loc='left')
axes[1].grid(True, axis='x', alpha=0.3)

axes[2].plot(t, ZZ, color='k', lw=0.8, label='ZZ')
axes[2].set_ylabel('Stress (Pa)')
axes[2].set_xlabel('Time (days from 1999-01-01)')
axes[2].legend(loc='upper right', frameon=False)
axes[2].set_title('Vertical normal stress', fontsize=10, loc='left')
axes[2].grid(True, axis='x', alpha=0.3)
axes[2].set_xlim(0, 30)

plt.tight_layout()
plt.savefig('docs/images/tidal_stress_example.png', dpi=150, bbox_inches='tight')
print('  saved docs/images/tidal_stress_example.png')
plt.close()

# ─────────────────────────────────────────────────────────────────────────────
# Figure 2: Boussinesq schematic — fixed label positions
# ─────────────────────────────────────────────────────────────────────────────
print('Making boussinesq_schematic.png ...')

fig, ax = plt.subplots(figsize=(9, 5.5))
ax.set_xlim(0, 10)
ax.set_ylim(-6.5, 1.5)
ax.set_aspect('equal')
ax.axis('off')
fig.patch.set_facecolor('#f8f9fa')
ax.set_facecolor('#f8f9fa')

# Earth half-space
ax.fill_between([0, 10], [0, 0], [-6.5, -6.5], color='#e8e0d8', alpha=0.6, zorder=1)
ax.plot([0, 10], [0, 0], color='#555', lw=2, zorder=5)

# Ocean (left of centre)
ax.fill_between([0.3, 4.2], [0, 0], [0.9, 0.9], color='#aed6f1', alpha=0.8, zorder=3)
ax.text(2.25, 1.2, 'Ocean tide load P', ha='center', va='bottom',
        fontsize=10, color='#1a5276', fontweight='bold')

# Load arrows (evenly spaced, not crowded)
for x in [0.8, 1.6, 2.4, 3.2, 4.0]:
    ax.annotate('', xy=(x, 0.02), xytext=(x, 0.85),
                arrowprops=dict(arrowstyle='->', color='#1a5276', lw=1.5))

# Earth surface label — right side, clear of ocean
ax.text(7.5, 0.25, 'Earth surface  (z = 0)',
        ha='center', va='bottom', fontsize=9, color='#444',
        bbox=dict(boxstyle='round,pad=0.2', facecolor='#f8f9fa',
                  edgecolor='none', alpha=0.8))

# Receiver star
rx, rz = 7.0, -4.0
ax.plot(rx, rz, '*', ms=18, color=ORANGE, zorder=10, markeredgecolor='#a04010', markeredgewidth=0.5)
ax.text(rx + 0.3, rz + 0.5, 'LFE receiver', ha='left', va='bottom',
        fontsize=10, color=ORANGE, fontweight='bold')
ax.text(rx + 0.3, rz + 0.1, f'depth z = {abs(rz)*8:.0f} km', ha='left', va='top',
        fontsize=9, color=ORANGE)

# Load point on surface above receiver
lx = 2.2
ax.plot(lx, 0, 'v', ms=8, color='#1a5276', zorder=8)

# R — dashed diagonal from load point to receiver
ax.annotate('', xy=(rx, rz), xytext=(lx, 0),
            arrowprops=dict(arrowstyle='->', color=GREEN, lw=1.5,
                            linestyle='dashed',
                            connectionstyle='arc3,rad=0.0'))
rmidx = (lx + rx) / 2 + 0.1
rmidz = rz / 2 - 0.3
ax.text(rmidx, rmidz, 'R = sqrt(r² + z²)',
        fontsize=9, color=GREEN, ha='center', rotation=-33,
        bbox=dict(boxstyle='round,pad=0.15', facecolor='#f8f9fa', edgecolor='none', alpha=0.9))

# r — horizontal distance arrow below surface
ax.annotate('', xy=(rx, -0.6), xytext=(lx, -0.6),
            arrowprops=dict(arrowstyle='<->', color='#333', lw=1.2))
ax.text((lx+rx)/2, -1.0, 'r  (surface distance)',
        ha='center', fontsize=9, color='#333')

# z — vertical depth arrow right of receiver
ax.annotate('', xy=(rx+0.8, rz), xytext=(rx+0.8, 0),
            arrowprops=dict(arrowstyle='<->', color='#333', lw=1.2))
ax.text(rx+1.1, rz/2, 'z', ha='left', va='center', fontsize=11, color='#333')

# Stress equations box — bottom left
eq_text = (
    "Boussinesq (1885) / Malvern (1969):\n"
    "Trr, Ttt, Tzz, Trz  →  err, ett, ezz, erz\n"
    "SPOTL near-field (distance < 10°) only"
)
ax.text(0.3, -5.6, eq_text, fontsize=8.5, color='#333', va='bottom',
        bbox=dict(boxstyle='round,pad=0.5', facecolor='white',
                  edgecolor='#aaa', alpha=0.95))

ax.set_title('Ocean tide loading at a buried receiver',
             fontsize=12, fontweight='bold', pad=10)

plt.tight_layout()
plt.savefig('docs/images/boussinesq_schematic.png', dpi=150, bbox_inches='tight')
print('  saved docs/images/boussinesq_schematic.png')
plt.close()

# ─────────────────────────────────────────────────────────────────────────────
# Figure 3: Boussinesq Green's function
# ─────────────────────────────────────────────────────────────────────────────
print('Making greens_function.png ...')

depth_km = 22.0
z  = depth_km * 1e3
a  = 6_371_136.0; g = 9.81; P = g
nu = 0.25; G = 3e10; E = 2*G*(1+nu); lam = 2*G*nu/(1-2*nu)

ds1 = np.arange(0.025, 0.995+0.005, 0.01)
ds2 = np.arange(1.05,  9.95+0.05,   0.10)
ds  = np.concatenate([ds1, ds2])
del_w = np.concatenate([np.full(len(ds1), 0.01), np.full(len(ds2), 0.10)])

bGF = np.zeros((len(ds), 4))
K = 1e12
for i, (deg, dw) in enumerate(zip(ds, del_w)):
    delta = deg * np.pi / 180
    r = 111_325 * deg; R = np.sqrt(r**2 + z**2)
    Trr = P/(2*np.pi*R**2)*(-3*r**2*z/R**3 + R*(1-2*nu)/(R+z))
    Ttt = P*(1-2*nu)/(2*np.pi*R**2)*(z/R - R/(R+z))
    Tzz = -3*P*z**3/(2*np.pi*R**5)
    Trz = -3*P*r*z**2/(2*np.pi*R**5)
    err = (1/E)*(Trr - nu*(Ttt+Tzz))
    ett = (1/E)*(Ttt - nu*(Trr+Tzz))
    ezz = (1/E)*(Tzz - nu*(Trr+Ttt))
    erz = Trz/(2*G)
    norm = 1e12*(a*delta)**2
    bous = np.array([err, ett, ezz, erz]) * norm
    ring = (2*np.sin(delta*0.5)/delta)**2
    Gtp  = bous / K * ring
    d = dw*np.pi/180; D = delta
    num = np.sin(D/2)*np.cos(d/4)+np.cos(D/2)*np.sin(d/4)
    den = np.sin(D/2)*np.cos(d/4)-np.cos(D/2)*np.sin(d/4)
    bGF[i] = Gtp * (np.log(num/den) if den > 0 else 0)

fig, axes = plt.subplots(1, 2, figsize=(10, 4.5))
fig.suptitle(f'Boussinesq depth Green\'s function  (z = {depth_km} km)',
             fontsize=12, fontweight='bold')

axes[0].plot(ds, bGF[:,0], color=BLUE,   lw=1.8, label='err (ETT / radial)')
axes[0].plot(ds, bGF[:,1], color=ORANGE, lw=1.8, label='ett (ELL / tangential)')
axes[0].axhline(0, color='k', lw=0.4)
axes[0].set_title('Horizontal strains', fontsize=10)
axes[0].set_xlabel('Angular distance (degrees)')
axes[0].set_ylabel('Green\'s function (normalised)')
axes[0].legend(frameon=False, fontsize=9)
axes[0].grid(True, alpha=0.25)

axes[1].plot(ds, bGF[:,2], color=GREEN,  lw=1.8, label='ezz (vertical normal)')
axes[1].plot(ds, bGF[:,3], color=PURPLE, lw=1.8, label='erz (vertical shear)')
axes[1].axhline(0, color='k', lw=0.4)
axes[1].set_title('Depth strains', fontsize=10)
axes[1].set_xlabel('Angular distance (degrees)')
axes[1].set_ylabel('Green\'s function (normalised)')
axes[1].legend(frameon=False, fontsize=9)
axes[1].grid(True, alpha=0.25)

for ax in axes:
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

plt.tight_layout()
plt.savefig('docs/images/greens_function.png', dpi=150, bbox_inches='tight')
print('  saved docs/images/greens_function.png')
plt.close()

print('\nDone. Images in docs/images/')
print('git add docs/images/ && git commit -m "Update README figures" && git push')
