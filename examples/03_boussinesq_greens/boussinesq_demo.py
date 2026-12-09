"""
boussinesq_demo.py
==================
Step-by-step walkthrough of the depth-dependent Green's function used in
SPOTL: The Remix for buried receivers.

The problem: a surface ocean load (pressure P at the surface) causes stress
and strain at a receiver buried at depth z. The standard Farrell (1972)
Green's functions describe the response at the surface. For a buried receiver
we need a correction, implemented here via the Boussinesq (1885) half-space
solution as formulated in Malvern (1969).

Run this script to see each step printed and plotted.

References
----------
Boussinesq, J. (1885). Application des potentiels à l'étude de l'équilibre
    et du mouvement des solides élastiques. Gauthier-Villars, Paris.
Malvern, L. E. (1969). Introduction to the Mechanics of a Continuous Medium.
    Prentice-Hall, Englewood Cliffs, NJ.
Farrell, W. E. (1972). Deformation of the Earth by surface loads.
    Rev. Geophys. Space Phys., 10, 761-797.
Agnew, D. C. (1997). NLOADF: a program for computing ocean-tide loading.
    J. Geophys. Res., 102, 5109-5110.
"""

import numpy as np
import matplotlib.pyplot as plt

# ─────────────────────────────────────────────────────────────────────────────
# Parameters
# ─────────────────────────────────────────────────────────────────────────────
depth_km = 22.0          # receiver depth [km]  — typical MTJ LFE depth
mu       = 3.0e10        # shear modulus [Pa]
nu       = 0.25          # Poisson's ratio
G        = mu
E        = 2*G*(1 + nu)
lam      = 2*G*nu / (1 - 2*nu)

z   = depth_km * 1e3    # depth [m]
a   = 6_371_136.0       # Earth radius [m]
g   = 9.81              # surface gravity [m/s²]
P   = 1.0 * g           # unit surface load [N/m²]  (1 kg/m² × g)

print("=" * 60)
print("BOUSSINESQ HALF-SPACE GREEN'S FUNCTION — STEP BY STEP")
print("=" * 60)
print(f"\nReceiver depth : {depth_km} km")
print(f"Elastic moduli : mu={mu:.2e} Pa  nu={nu}  E={E:.2e} Pa")
print(f"Unit load      : P = {P:.2f} N/m²  (1 kg/m² × g)")

# ─────────────────────────────────────────────────────────────────────────────
# STEP 1: Distance grid (degrees) — same as SPOTL's makegreen
# ─────────────────────────────────────────────────────────────────────────────
print("\n" + "─"*60)
print("STEP 1: Distance grid")
print("─"*60)

ds1 = np.arange(0.025, 0.995 + 0.005, 0.01)   #  98 pts — fine,   0.025–0.995°
ds2 = np.arange(1.05,  9.95  + 0.05,  0.10)   #  90 pts — fine,   1.05–9.95°
ds3 = np.arange(10.25, 89.75 + 0.25,  0.50)   # 160 pts — coarse, 10.25–89.75°
ds4 = np.arange(90.5,  179.5 + 0.5,   1.00)   #  90 pts — coarse, 90.5–179.5°
ds  = np.concatenate([ds1, ds2, ds3, ds4])     # 438 pts total

del_width = np.concatenate([
    np.full(len(ds1), 0.01),
    np.full(len(ds2), 0.10),
    np.full(len(ds3), 0.50),
    np.full(len(ds4), 1.00),
])

n_fine = len(ds1) + len(ds2)   # 188 rows — Boussinesq used here
print(f"  Total distance points : {len(ds)}")
print(f"  Near-field (< 10°)    : {n_fine} points (Boussinesq applied)")
print(f"  Far-field  (≥ 10°)    : {len(ds)-n_fine} points (zeros for depth strains)")

# ─────────────────────────────────────────────────────────────────────────────
# STEP 2: Boussinesq stress tensor (cylindrical coordinates)
# ─────────────────────────────────────────────────────────────────────────────
print("\n" + "─"*60)
print("STEP 2: Boussinesq stress (Malvern 1969, §6.4)")
print("─"*60)
print("""
  For a point load P at the surface of a half-space, the stress
  at (r, z) in cylindrical coordinates is:

    T_rr = P/(2π R²) × [−3r²z/R³ + R(1−2ν)/(R+z)]
    T_tt = P(1−2ν)/(2π R²) × [z/R − R/(R+z)]
    T_zz = −3P z³ / (2π R⁵)
    T_rz = −3P r z² / (2π R⁵)

  where r = surface distance, R = √(r² + z²)
""")

bous = np.zeros((len(ds), 4))   # [e_rr, e_tt, e_zz, e_rz]

for j, deg in enumerate(ds):
    delta = deg * np.pi / 180.0
    r     = 111_325.0 * deg         # surface distance [m]
    R     = np.sqrt(r**2 + z**2)

    # Boussinesq stress
    Trr = P / (2*np.pi * R**2) * (-3*r**2*z/R**3 + R*(1-2*nu)/(R+z))
    Ttt = P*(1-2*nu) / (2*np.pi * R**2) * (z/R - R/(R+z))
    Tzz = -3*P*z**3 / (2*np.pi * R**5)
    Trz = -3*P*r*z**2 / (2*np.pi * R**5)

    # Strain via Hooke's law
    err = (1/E) * (Trr - nu*(Ttt + Tzz))
    ett = (1/E) * (Ttt - nu*(Trr + Tzz))
    ezz = (1/E) * (Tzz - nu*(Trr + Ttt))
    erz = Trz / (2*G)

    # SPOTL normalisation: multiply by (a·Δ)² × 10¹²
    norm = 1e12 * (a * delta)**2
    bous[j, 0] = err * norm
    bous[j, 1] = ett * norm
    bous[j, 2] = ezz * norm
    bous[j, 3] = erz * norm

print(f"  At Δ=0.1°, z={depth_km} km:")
idx = np.argmin(np.abs(ds - 0.1))
print(f"    e_rr = {bous[idx,0]:.4e}  (normalised)")
print(f"    e_tt = {bous[idx,1]:.4e}")
print(f"    e_zz = {bous[idx,2]:.4e}")
print(f"    e_rz = {bous[idx,3]:.4e}")

# ─────────────────────────────────────────────────────────────────────────────
# STEP 3: SPOTL ring-area normalisation
# ─────────────────────────────────────────────────────────────────────────────
print("\n" + "─"*60)
print("STEP 3: Ring-area normalisation")
print("─"*60)
print("""
  SPOTL integrates loads in annular rings. Each Green's function
  value is weighted by the ring solid-angle factor:

    w(Δ) = (2 sin(Δ/2) / Δ_rad)²

  This corrects for the difference between the flat-Earth distance r
  and the spherical arc Δ.
""")

K   = 1e12
Gtp = np.zeros((len(ds), 4))
for i in range(len(ds)):
    d_rad    = ds[i] * np.pi / 180.0
    ring_fac = (2 * np.sin(d_rad * 0.5) / d_rad)**2
    Gtp[i, :] = bous[i, :] / K * ring_fac

# ─────────────────────────────────────────────────────────────────────────────
# STEP 4: Log-integral (ignewt-style integration kernel)
# ─────────────────────────────────────────────────────────────────────────────
print("\n" + "─"*60)
print("STEP 4: Log-integral (SPOTL's ignewt kernel)")
print("─"*60)
print("""
  SPOTL integrates over each annular ring of width δ using:

    fac = log[ (sin(Δ/2)cos(δ/4) + cos(Δ/2)sin(δ/4)) /
               (sin(Δ/2)cos(δ/4) − cos(Δ/2)sin(δ/4)) ]

  This is equivalent to log(tan((Δ+δ/2)/4) / tan((Δ−δ/2)/4))
  and accounts for the azimuthal integration of the ring.
""")

bGF = np.zeros((len(ds), 4))
for i in range(len(ds)):
    D   = ds[i]        * np.pi / 180.0
    d   = del_width[i] * np.pi / 180.0
    num = np.sin(D/2)*np.cos(d/4) + np.cos(D/2)*np.sin(d/4)
    den = np.sin(D/2)*np.cos(d/4) - np.cos(D/2)*np.sin(d/4)
    fac = np.log(num / den) if den > 0 else 0.0
    bGF[i, :] = Gtp[i, :] * fac

print(f"  At Δ=1°, z={depth_km} km (after full normalisation):")
idx = np.argmin(np.abs(ds - 1.0))
print(f"    e_rr (ETT) = {bGF[idx,0]:.4e}")
print(f"    e_tt (ELL) = {bGF[idx,1]:.4e}")
print(f"    e_zz       = {bGF[idx,2]:.4e}")
print(f"    e_rz       = {bGF[idx,3]:.4e}")

# ─────────────────────────────────────────────────────────────────────────────
# STEP 5: Assembly of the 9-column Green's function file
# ─────────────────────────────────────────────────────────────────────────────
print("\n" + "─"*60)
print("STEP 5: Assembly of depth Green's function")
print("─"*60)
print(f"""
  The final Green's function file has 9 columns:

    Col 1-4  : u, v, gravity, tilt        — from surface Earth model (all Δ)
    Col 5    : ETT (e_rr)                  — Boussinesq, Δ < 10° only; 0 beyond
    Col 6    : ELL (e_tt)                  — Boussinesq, Δ < 10° only; 0 beyond
    Col 7    : potential                   — from surface Earth model (all Δ)
    Col 8    : e_zz (vertical normal)      — Boussinesq, Δ < 10° only; 0 beyond
    Col 9    : e_rz (vertical shear)       — Boussinesq, Δ < 10° only; 0 beyond

  The near-field cutoff at 10° ({n_fine} grid points) is where the
  Boussinesq half-space approximation breaks down — at large distances
  the spherical Earth corrections to the stress field become significant.

  For cols 1-4 and 7 (displacement/gravity/tilt/potential), the real
  elastic Earth response from the Farrell Green's functions is used at
  ALL distances, since those quantities are well-modelled by the
  spherical Earth theory at all ranges.
""")

# ─────────────────────────────────────────────────────────────────────────────
# STEP 6: Plots
# ─────────────────────────────────────────────────────────────────────────────
print("─"*60)
print("STEP 6: Plotting strain components vs. distance")
print("─"*60)

fig, axes = plt.subplots(2, 2, figsize=(10, 8))
fig.suptitle(f'Boussinesq depth Green\'s function  (z = {depth_km} km)', fontsize=13)

labels  = ['$e_{rr}$ (ETT)', '$e_{tt}$ (ELL)', '$e_{zz}$', '$e_{rz}$']
colors  = ['steelblue', 'darkorange', 'green', 'crimson']

for ax, col, label, color in zip(axes.flat, range(4), labels, colors):
    near = ds[:n_fine]
    vals = bGF[:n_fine, col]
    ax.plot(near, vals, color=color, lw=1.5, label='Boussinesq (near-field)')
    ax.axvline(10.0, color='gray', ls='--', lw=0.8, label='10° cutoff')
    ax.axhline(0,    color='k',    ls='-',  lw=0.4)
    ax.set_xlabel('Angular distance Δ (degrees)')
    ax.set_ylabel('Green\'s function (normalised)')
    ax.set_title(label)
    ax.legend(fontsize=8)
    ax.set_xlim(0, 10)

plt.tight_layout()
plt.savefig('boussinesq_greens.png', dpi=150)
print("  Saved: boussinesq_greens.png")
plt.show()

print("\n" + "="*60)
print("Summary")
print("="*60)
print(f"""
  The Boussinesq solution gives the strain at depth z under a
  unit point load P at the surface. SPOTL applies it in the near
  field (Δ < 10°) where the flat half-space approximation is valid.

  For LFEs at z = {depth_km} km, the dominant contribution comes from
  ocean tiles within ~5° of the receiver — well within the near-field.

  Depth amplification relative to surface:
    At Δ=0.5°:  e_rz/e_rr ≈ {bGF[np.argmin(np.abs(ds-0.5)),3]/max(abs(bGF[np.argmin(np.abs(ds-0.5)),0]),1e-30):.2f}
    (vertical shear can be comparable to radial strain near source)
""")
