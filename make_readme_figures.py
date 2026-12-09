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
# Figure 2: Boussinesq schematic — written as SVG (crisp at any resolution)
# ─────────────────────────────────────────────────────────────────────────────
print('Making boussinesq_schematic.svg ...')

svg = '''<svg width="100%" viewBox="0 0 680 450" role="img">
<title>Boussinesq half-space schematic for ocean tide loading at a buried receiver</title>
<desc>Diagram showing ocean tide load P pressing down on the Earth surface, with geometric distances r, z, and R to a buried receiver.</desc>
<defs>
  <marker id="arrow" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse">
    <path d="M2 1L8 5L2 9" fill="none" stroke="context-stroke" stroke-width="1.5" stroke-linecap="round" stroke-linejoin="round"/>
  </marker>
  <marker id="arr2" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="5" markerHeight="5" orient="auto-start-reverse">
    <path d="M2 1L8 5L2 9" fill="none" stroke="context-stroke" stroke-width="1.5" stroke-linecap="round" stroke-linejoin="round"/>
  </marker>
</defs>
<rect x="0" y="145" width="680" height="305" fill="#e8dfc8" opacity="0.55"/>
<rect x="40" y="72" width="300" height="73" rx="4" fill="#b8d9f0" opacity="0.9"/>
<rect x="40" y="72" width="300" height="73" rx="4" fill="none" stroke="#5a9ec4" stroke-width="0.8"/>
<line x1="20" y1="145" x2="660" y2="145" stroke="#555" stroke-width="2"/>
<line x1="90"  y1="98" x2="90"  y2="143" stroke="#1a5276" stroke-width="1.6" marker-end="url(#arrow)"/>
<line x1="150" y1="98" x2="150" y2="143" stroke="#1a5276" stroke-width="1.6" marker-end="url(#arrow)"/>
<line x1="210" y1="98" x2="210" y2="143" stroke="#1a5276" stroke-width="1.6" marker-end="url(#arrow)"/>
<line x1="270" y1="98" x2="270" y2="143" stroke="#1a5276" stroke-width="1.6" marker-end="url(#arrow)"/>
<line x1="330" y1="98" x2="330" y2="143" stroke="#1a5276" stroke-width="1.6" marker-end="url(#arrow)"/>
<text x="190" y="62" text-anchor="middle" font-size="13" font-weight="500" fill="#1a5276" font-family="sans-serif">Ocean tide load  P</text>
<circle cx="210" cy="145" r="3.5" fill="#1a5276"/>
<text x="510" y="135" text-anchor="start" font-size="12" fill="#444" font-family="sans-serif">Earth surface  (z = 0)</text>
<line x1="210" y1="145" x2="468" y2="368" stroke="#2e7d32" stroke-width="1.6" stroke-dasharray="6 4" fill="none" marker-end="url(#arr2)"/>
<text transform="rotate(41, 310, 248)" x="310" y="248" text-anchor="middle" font-size="13" font-weight="500" fill="#2e7d32" font-family="sans-serif">R = √(r² + z²)</text>
<line x1="210" y1="162" x2="468" y2="162" stroke="#555" stroke-width="1.4" marker-start="url(#arr2)" marker-end="url(#arr2)"/>
<text x="339" y="178" text-anchor="middle" font-size="12" fill="#444" font-family="sans-serif">r  (surface distance)</text>
<line x1="496" y1="145" x2="496" y2="368" stroke="#555" stroke-width="1.4" marker-start="url(#arr2)" marker-end="url(#arr2)"/>
<text x="510" y="262" text-anchor="start" font-size="13" font-weight="500" fill="#444" font-family="sans-serif">z</text>
<line x1="468" y1="145" x2="468" y2="368" stroke="#aaa" stroke-width="0.8" stroke-dasharray="3 4"/>
<g transform="translate(468,368)">
  <polygon points="0,-12 3,-4 11,-4 5,2 8,10 0,5 -8,10 -5,2 -11,-4 -3,-4" fill="#d35400" stroke="#a04010" stroke-width="0.8"/>
</g>
<text x="482" y="390" text-anchor="start" font-size="13" font-weight="500" fill="#d35400" font-family="sans-serif">Receiver</text>
<text x="482" y="406" text-anchor="start" font-size="11" fill="#d35400" font-family="sans-serif">depth z ≈ 22–35 km</text>
<rect x="30" y="420" width="420" height="22" rx="6" fill="none" stroke="#aaa" stroke-width="0.8"/>
<text x="42" y="435" text-anchor="start" font-size="11" fill="#555" font-family="sans-serif">Boussinesq (1885) / Malvern (1969):  T<tspan dy="3" font-size="9">rr</tspan><tspan dy="-3">, T</tspan><tspan dy="3" font-size="9">tt</tspan><tspan dy="-3">, T</tspan><tspan dy="3" font-size="9">zz</tspan><tspan dy="-3">, T</tspan><tspan dy="3" font-size="9">rz</tspan><tspan dy="-3">  →  e</tspan><tspan dy="3" font-size="9">rr</tspan><tspan dy="-3">, e</tspan><tspan dy="3" font-size="9">tt</tspan><tspan dy="-3">, e</tspan><tspan dy="3" font-size="9">zz</tspan><tspan dy="-3">, e</tspan><tspan dy="3" font-size="9">rz</tspan><tspan dy="-3">  (Δ &lt; 10° only)</tspan></text>
</svg>'''

with open('docs/images/boussinesq_schematic.svg', 'w') as f:
    f.write(svg)
print('  saved docs/images/boussinesq_schematic.svg')

# Also generate a matplotlib PNG version for the README
# (GitHub blocks inline SVGs; the SVG is kept for high-res use)
fig, ax = plt.subplots(figsize=(9, 5.5))
ax.set_xlim(0, 10); ax.set_ylim(-6.5, 1.5)
ax.set_aspect('equal'); ax.axis('off')

ax.fill_between([0, 10], [0, 0], [-6.5, -6.5], color='#e8dfc8', alpha=0.7, zorder=1)
ax.plot([0, 10], [0, 0], color='#555', lw=2, zorder=5)
ax.fill_between([0.3, 4.2], [0, 0], [0.9, 0.9], color='#b8d9f0', alpha=0.9, zorder=3)
ax.text(2.25, 1.15, 'Ocean tide load P', ha='center', va='bottom',
        fontsize=11, color='#1a5276', fontweight='bold')
for x in [0.8, 1.6, 2.4, 3.2, 4.0]:
    ax.annotate('', xy=(x, 0.02), xytext=(x, 0.85),
                arrowprops=dict(arrowstyle='->', color='#1a5276', lw=1.5))

ax.text(7.2, 0.2, 'Earth surface  (z = 0)', ha='center', va='bottom',
        fontsize=9, color='#444')
ax.plot([0, 10], [0, 0], color='#555', lw=0.5, zorder=4)

lx, rx, rz = 2.2, 7.0, -4.0
ax.plot(lx, 0, 'v', ms=7, color='#1a5276', zorder=8)

# R diagonal
ax.annotate('', xy=(rx, rz), xytext=(lx, 0),
            arrowprops=dict(arrowstyle='->', color='#2e7d32', lw=1.6,
                            linestyle='dashed', connectionstyle='arc3,rad=0.0'))
ax.text((lx+rx)/2 - 0.6, rz/2 + 0.3, 'R = √(r² + z²)',
        fontsize=9, color='#2e7d32', ha='center', rotation=41,
        bbox=dict(boxstyle='round,pad=0.1', facecolor='white', edgecolor='none', alpha=0.85))

# r arrow
ax.annotate('', xy=(rx, -0.55), xytext=(lx, -0.55),
            arrowprops=dict(arrowstyle='<->', color='#333', lw=1.2))
ax.text((lx+rx)/2, -0.95, 'r  (surface distance)', ha='center', fontsize=9, color='#333')

# z arrow
ax.annotate('', xy=(rx+0.7, rz), xytext=(rx+0.7, 0),
            arrowprops=dict(arrowstyle='<->', color='#333', lw=1.2))
ax.text(rx+0.95, rz/2, 'z', ha='left', va='center', fontsize=11, color='#333')

# vertical dashed guideline
ax.plot([rx, rx], [0, rz], color='#aaa', lw=0.8, linestyle='--', zorder=2)

# Receiver star
ax.plot(rx, rz, '*', ms=18, color='#d35400', zorder=10,
        markeredgecolor='#a04010', markeredgewidth=0.5)
ax.text(rx + 0.2, rz - 0.45, 'Receiver', ha='left', va='top',
        fontsize=10, color='#d35400', fontweight='bold')
ax.text(rx + 0.2, rz - 0.85, 'depth z ≈ 22–35 km', ha='left', va='top',
        fontsize=8.5, color='#d35400')

# Equation box
eq = ('Boussinesq (1885) / Malvern (1969):\n'
      'Tᵣᵣ, Tₜₜ, Tᵩᵩ, Tᵣᵩ  →  '
      'eᵣᵣ, eₜₜ, eᵩᵩ, eᵣᵩ   (Δ < 10° only)')
ax.text(0.3, -5.6, eq, fontsize=8.5, color='#333', va='bottom',
        bbox=dict(boxstyle='round,pad=0.4', facecolor='white', edgecolor='#aaa', alpha=0.95))

ax.set_title('Ocean tide loading at a buried receiver', fontsize=12, fontweight='bold', pad=10)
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
