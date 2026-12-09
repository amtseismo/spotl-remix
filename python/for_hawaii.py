"""
for_aaron.py  –  Python port of for_aaron.m + get_tides.m
Computes tidal stress tensor at a Hawaii location.

Output columns: EE, NN, ZZ, EN, EZ, NZ  (matches for_aaron.m order)
"""
import os, sys
import numpy as np

SPOTL_ROOT = '/Users/amt/Documents/MATLABSPOTL/spotl'
os.environ.setdefault('SPOTL_DATA_DIR', os.path.join(SPOTL_ROOT, 'lndsea'))
sys.path.insert(0, '/Users/amt/Documents/MATLABSPOTL2026/spotl_python')

import spotl
from spotl.greens_func import greens_func as _greens_func

# ── Parameters from for_aaron.m ──────────────────────────────────────────────
year=1999; month=1; day=1; hr=0; minute=0; sec=0
dt   = 900
leng = 736320

lat =  19.805984428571428
lon = -155.48982871428572
dep =  23.821428571428573

# Lamé parameters: mu and lambda given directly (from lame_params call)
mu_val  = 2.66e10
lam_val = 3.42e10
G   = mu_val
lam = lam_val
nu  = lam / (2*(lam + G))
E   = G * (3*lam + 2*G) / (lam + G)
K   = lam + 2*G/3
lame = dict(mu=G, nu=nu, G=G, E=E, K=K, lam=lam, **{'lambda': lam})
print(f'Lamé: mu={G:.3e}  lambda={lam:.3e}  nu={nu:.4f}')

# ── Green's function (from get_tides.m: green.bou.<dep>) ─────────────────────
base_green = os.path.join(SPOTL_ROOT, 'green', 'green.gbocen.wef.p01.cm')
green_path = _greens_func(dep, lame,
                          out_dir=os.path.join(SPOTL_ROOT, 'green'),
                          base_green_path=base_green)
print(f'Green function: {os.path.basename(green_path)}')

# ── Tide models (from get_tides.m) ────────────────────────────────────────────
darwin_symbols = ['k1', 'k2', 'm2', 'n2', 'o1', 'p1', 'q1', 's2']
poly_file      = os.path.join(SPOTL_ROOT, 'polys', 'poly.hawaii')

station = spotl.make_station('station', lat=lat, long=lon, height=0.0)
green   = spotl.read_greens_function_file(green_path)
poly_wc = spotl.read_polygon_file(poly_file)

load_tides = []
for darwin in darwin_symbols:
    # World model — region OUTSIDE Hawaii polygon
    tm_world = spotl.read_tide_model_file(
        os.path.join(SPOTL_ROOT, 'tidmod', f'{darwin}.osu.tpxo72.2010.txt'))
    lt_world = spotl.nloadf(station, tm_world, green, modo='l',
                            polygon_exclude=poly_wc)
    # Local Hawaii model — region INSIDE Hawaii polygon
    tm_local = spotl.read_tide_model_file(
        os.path.join(SPOTL_ROOT, 'tidmod', f'{darwin}.osu.hawaii.2010.txt'))
    lt_local = spotl.nloadf(station, tm_local, green, modo='l',
                            polygon_include=poly_wc)
    load_tides.extend(lt_world)
    load_tides.extend(lt_local)

load_tides = spotl.combine_tide_struct(*load_tides)

# ── Time series (from get_tides.m) ────────────────────────────────────────────
start_time = [year, month, day, hr, minute, sec]

# Load strain: [EE, NN, NE, EZ, NZ, ZZ]
load_strain = spotl.hartid(
    load_tides, 'strain',
    n_terms=leng, sample_interval=dt,
    start_time=start_time, time_format='ymdhms',
)

# Body tide strain: [EE, NN, NE]
body_tides  = spotl.compute_earth_tide(load_tides)
body_strain = spotl.hartid(
    body_tides, 'strain',
    n_terms=leng, sample_interval=dt,
    start_time=start_time, time_format='ymdhms',
)
# Free-surface BC: σ_ZZ=0 → ε_ZZ = -ν/(1-ν)*(εEE+εNN)
ezz_body = -nu/(1-nu) * (body_strain[:, 0] + body_strain[:, 1])
body_strain = np.hstack([body_strain, ezz_body[:, np.newaxis]])
# body_strain columns: [EE, NN, NE, ZZ]

# ── Strain → stress (vectorized) ─────────────────────────────────────────────
s = 1e-9  # nanostrain → dimensionless

tr_b = s * (body_strain[:,0] + body_strain[:,1] + body_strain[:,3])
bEE = lam*tr_b + 2*G*s*body_strain[:,0]
bNN = lam*tr_b + 2*G*s*body_strain[:,1]
bZZ = lam*tr_b + 2*G*s*body_strain[:,3]
bNE = 2*G*s*body_strain[:,2]

tr_l = s * (load_strain[:,0] + load_strain[:,1] + load_strain[:,5])
lEE = lam*tr_l + 2*G*s*load_strain[:,0]
lNN = lam*tr_l + 2*G*s*load_strain[:,1]
lZZ = lam*tr_l + 2*G*s*load_strain[:,5]
lNE = 2*G*s*load_strain[:,2]
lEZ = 2*G*s*load_strain[:,3]
lNZ = 2*G*s*load_strain[:,4]

# ── Output: EE, NN, ZZ, EN, EZ, NZ (matches for_aaron.m column order) ────────
out = np.column_stack([
    bEE + lEE,   # EE
    bNN + lNN,   # NN
    bZZ + lZZ,   # ZZ
    bNE + lNE,   # EN
    lEZ,         # EZ (body tide has no EZ)
    lNZ,         # NZ (body tide has no NZ)
])

out_file = 'tides_for_aaron_hawaii_24_python.txt'
header = (
    f'Hawaii tidal stress\n'
    f'lat={lat:.6f}  lon={lon:.6f}  depth={dep:.6f} km\n'
    f'start={year}-{month:02d}-{day:02d}T{hr:02d}:{minute:02d}:{sec:02d}  dt={dt}s  nsamples={leng}\n'
    f'lame: mu={G:.3e}  lambda={lam:.3e}  nu={nu:.4f}  G={G:.3e}  E={E:.3e}\n'
    f'world_model=.osu.tpxo72.2010.txt  local_model=.osu.hawaii.2010.txt\n'
    f'polygon=poly.hawaii\n'
    f'green_function={os.path.basename(green_path)}\n'
    f'columns: EE  NN  ZZ  EN  EZ  NZ  [Pa]'
)
np.savetxt(out_file, out, delimiter=',', fmt='%.6g', header=header)
print(f'Wrote {out_file}  ({leng} samples)')
print(f'Col stds: {np.std(out, axis=0)}')
