"""
for_cascadia.py  –  Python port of for_cascadia.m
Computes tidal stress tensors for all Cascadia LFE families.

Input:  lfe_locations.npy  – (N, 4) array [family_id, lat, lon, depth_km]
Output: cascadia_<fam>.dat per family, columns: EE, NN, NE, EZ, NZ, ZZ

Time range: 2003-01-01 to 2006-06-30, 15-minute samples (122592 total)
"""
import os, sys
import numpy as np

SPOTL_ROOT = '/Users/amt/Documents/MATLABSPOTL/spotl'
os.environ.setdefault('SPOTL_DATA_DIR', os.path.join(SPOTL_ROOT, 'lndsea'))
sys.path.insert(0, '/Users/amt/Documents/MATLABSPOTL2026/spotl_python')

import spotl
from spotl.greens_func import greens_func as _greens_func

# ── Time axis ─────────────────────────────────────────────────────────────────
start = dict(year=2003, month=1, day=1, hr=0, minute=0, sec=0)
dt    = 900          # 15-minute sample interval [s]
leng  = 1277 * 24 * 4   # 2003-01-01 → 2006-06-30 = 1277 days = 122592 samples

# ── Lamé parameters (from for_cascadia.m: mu=3e10, nu=0.25) ──────────────────
mu = 3e10; nu = 0.25
G  = mu;   E  = 2*G*(1+nu);  lam = 2*G*nu/(1-2*nu)
lame = dict(mu=mu, nu=nu, G=G, E=E, K=lam+2*G/3, lam=lam, **{'lambda': lam})

# ── Tide model settings (from for_cascadia.m) ─────────────────────────────────
world_mod      = '.osu.tpxo72atlas.2011.txt'   # + .txt for Python file lookup
local_mod      = '.osu.usawest.2010.txt'
darwin_symbols = ['k1', 'k2', 'm2', 'n2', 'o1', 'p1', 'q1', 's2']
poly_file      = os.path.join(SPOTL_ROOT, 'polys', 'poly.westcoastusa')
poly_wc        = spotl.read_polygon_file(poly_file)

# ── LFE family locations ──────────────────────────────────────────────────────
locs = np.load('/Users/amt/Documents/MATLABSPOTL2026/spotl_python/spotl/lfe_locations.npy')
# columns: [family_id, lat, lon, depth_km]

base_green = os.path.join(SPOTL_ROOT, 'green', 'green.gbocen.wef.p01.cm')

print(f'Processing {len(locs)} families, {leng} samples each ...')

for row in locs:
    fam = int(row[0])
    lat = row[1]
    lon = row[2]
    dep = row[3]

    out_file = f'cascadia_{fam}.dat'
    print(f'  Family {fam:3d}  lat={lat:.4f}  lon={lon:.4f}  dep={dep:.2f} km', flush=True)

    # Depth-specific Green's function
    green_path = _greens_func(dep, lame,
                              out_dir=os.path.join(SPOTL_ROOT, 'green'),
                              base_green_path=base_green)

    station = spotl.make_station('station', lat=lat, long=lon, height=0.0)
    green   = spotl.read_greens_function_file(green_path)

    # Load tides: world (outside polygon) + local (inside polygon)
    load_tides = []
    for darwin in darwin_symbols:
        tm_w = spotl.read_tide_model_file(
            os.path.join(SPOTL_ROOT, 'tidmod', f'{darwin}{world_mod}'))
        lt_w = spotl.nloadf(station, tm_w, green, modo='l', polygon_exclude=poly_wc)
        tm_l = spotl.read_tide_model_file(
            os.path.join(SPOTL_ROOT, 'tidmod', f'{darwin}{local_mod}'))
        lt_l = spotl.nloadf(station, tm_l, green, modo='l', polygon_include=poly_wc)
        load_tides.extend(lt_w)
        load_tides.extend(lt_l)
    load_tides = spotl.combine_tide_struct(*load_tides)

    start_time = [start['year'], start['month'], start['day'],
                  start['hr'], start['minute'], start['sec']]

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

    # Strain → stress (vectorized over all time steps at once)
    s = 1e-9  # nanostrain → dimensionless

    # Body tide: diagonal + NE shear only (no depth terms)
    # trace = EE + NN + ZZ
    tr_b = s * (body_strain[:,0] + body_strain[:,1] + body_strain[:,3])
    bEE = lam*tr_b + 2*G*s*body_strain[:,0]
    bNN = lam*tr_b + 2*G*s*body_strain[:,1]
    bZZ = lam*tr_b + 2*G*s*body_strain[:,3]
    bNE = 2*G*s*body_strain[:,2]
    bEZ = np.zeros(leng)
    bNZ = np.zeros(leng)

    # Load tide: full 3×3 symmetric tensor
    tr_l = s * (load_strain[:,0] + load_strain[:,1] + load_strain[:,5])
    lEE = lam*tr_l + 2*G*s*load_strain[:,0]
    lNN = lam*tr_l + 2*G*s*load_strain[:,1]
    lZZ = lam*tr_l + 2*G*s*load_strain[:,5]
    lNE = 2*G*s*load_strain[:,2]
    lEZ = 2*G*s*load_strain[:,3]
    lNZ = 2*G*s*load_strain[:,4]

    outsig = np.column_stack([
        bEE + lEE,   # EE
        bNN + lNN,   # NN
        bNE + lNE,   # NE
        bEZ + lEZ,   # EZ
        bNZ + lNZ,   # NZ
        bZZ + lZZ,   # ZZ
    ])

    header = (
        f'Cascadia LFE tidal stress  |  family={fam}\n'
        f'lat={lat:.6f}  lon={lon:.6f}  depth={dep:.4f} km\n'
        f'start=2003-01-01T00:00:00  dt={dt}s  nsamples={leng}\n'
        f'lame: mu={mu:.3e}  lambda={lam:.3e}  nu={nu:.4f}  G={G:.3e}  E={E:.3e}\n'
        f'world_model={world_mod}  local_model={local_mod}\n'
        f'polygon={os.path.basename(poly_file)}\n'
        f'green_function={os.path.basename(green_path)}\n'
        f'columns: EE  NN  NE  EZ  NZ  ZZ  [Pa]'
    )
    np.savetxt(out_file, outsig, header=header)
    print(f'    → wrote {out_file}  std(EZ)={np.std(outsig[:,3]):.1f} Pa', flush=True)

print('Done.')
