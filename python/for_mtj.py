"""
for_mtj.py  –  Python port of for_mtj.m
Driver that computes tidal stress tensors for LFE (Low Frequency Earthquake) families.

Usage
-----
Run everything:
    python for_mtj.py

Or call individual functions from another script:
    from for_mtj import get_tides, akirich, lame_params

Requirements
------------
- The spotl package (spotl_python/) must be on the Python path.
- Data directories (tidmod/, green/, polys/) must be accessible.
- LFE_relocs_run3.txt: columns [family_id, lat, lon, depth_km]
- Set SPOTL_DATA_DIR to the directory containing lndsea.ind + lndsea_mat.bit.
"""

import os
import numpy as np

# ── Point to the SPOTL data files ───────────────────────────────────────────
SPOTL_ROOT = '/Users/amt/Documents/MATLABSPOTL/spotl'
os.environ.setdefault('SPOTL_DATA_DIR', os.path.join(SPOTL_ROOT, 'lndsea'))

# ── Earth model for Green's functions ────────────────────────────────────────
# Controls both:
#   (a) displacement/gravity/tilt/potential loading outputs
#   (b) far-field (>10°) surface strain (ETT/ELL) in the depth Green's function
# The Boussinesq solution is always used for near-field (<10°) depth strain
# regardless of this choice.
#
# Options:
#   'ocean'        – Harkrider (1970) ocean crust model
#                    (green.gbocen.wef.p01.cm)
#   'continental'  – Farrell (1972) continental shield model
#                    (green.gbcont.wef.p01.cm)
#   'average'      – Gutenberg-Bullen average Earth model  ← recommended for MTJ
#                    (green.gbaver.wef.p01.cm)
# Base Green's function used to build the depth-specific Boussinesq file.
# 'matlab_default' uses the plain 'green' file that the original MATLAB code
# loads via `load green` — this is the correct choice for reproducing MATLAB output.
# Alternatively set to 'ocean', 'continental', or 'average' for a named model.
EARTH_MODEL = 'matlab_default'

_EARTH_MODEL_FILES = {
    'matlab_default': 'green',                  # plain 438×7 matrix (MATLAB default)
    'ocean':          'green.gbocen.wef.p01.cm',
    'continental':    'green.gbcont.wef.p01.cm',
    'average':        'green.gbaver.wef.p01.cm',
}
if EARTH_MODEL not in _EARTH_MODEL_FILES:
    raise ValueError(f"Unknown EARTH_MODEL {EARTH_MODEL!r}. "
                     f"Choose from: {list(_EARTH_MODEL_FILES)}")

import spotl
from spotl.greens_func import greens_func as _greens_func


# ============================================================================
# Lamé parameter helper
# ============================================================================

def lame_params(mu, nu):
    """
    Compute the full set of elastic moduli from shear modulus mu and
    Poisson's ratio nu.

    Parameters
    ----------
    mu : float  Shear modulus [Pa]
    nu : float  Poisson's ratio (dimensionless)

    Returns
    -------
    dict with keys: mu, nu, G, E, K, lambda
    """
    G = mu
    E = 2 * G * (1 + nu)
    lam = 2 * G * nu / (1 - 2 * nu)        # λ  (Lamé's first parameter)
    K = lam + 2 * G / 3                     # bulk modulus
    return {'mu': mu, 'nu': nu, 'G': G, 'E': E, 'K': K, 'lambda': lam}


# ============================================================================
# Main driver
# ============================================================================

def run_all():
    """
    Port of setopts() / the main loop in for_mtj.m.
    Loops over all LFE families and writes one output file per family.
    """
    # ── Time-axis parameters ─────────────────────────────────────────────────
    start = dict(year=2018, month=1, day=1, hr=0, minute=0, sec=0)
    dt    = 900          # sample interval [s]  (15 minutes)
    from datetime import date
    number_of_days = (date(2025, 1, 1) - date(2018, 1, 1)).days
    leng  = number_of_days * 24 * 4   # number of 15-minute samples

    # ── Tide-model settings ──────────────────────────────────────────────────
    world_mod      = '.osu.tpxo72atlas.2011.txt'
    local_mod      = '.osu.usawest.2010.txt'
    darwin_symbols = ['k1', 'k2', 'm2', 'n2', 'o1', 'p1', 'q1', 's2']
    poly_file      = os.path.join(SPOTL_ROOT, 'polys', 'poly.westcoastusa')

    # ── LFE family locations ─────────────────────────────────────────────────
    locs = np.loadtxt('/Users/amt/Documents/2025_mtjlfetides/LFE_relocs_run3.txt')
    # Columns: [family_id, lat, lon, depth_km]

    lame = lame_params(mu=3e10, nu=0.25)

    for row in locs:
        fam = int(row[0])
        lat = row[1]
        lon = row[2]
        dep = row[3]

        # Build depth-specific Green's function
        # NOTE: greens_func() generates a custom depth-dependent Green's function
        # for use with sub-surface loading.  Provide your own implementation or
        # pre-generated files; see greens_func() stub below.
        green_path = greens_func(dep, lame,
                                 out_dir=os.path.join(SPOTL_ROOT, 'green'))

        opts = dict(
            fam=fam, lat=lat, lon=lon, dep=dep,
            lame=lame,
            world_mod=world_mod, local_mod=local_mod,
            darwin_symbols=darwin_symbols,
            poly_file=poly_file,
            green_path=green_path,
            leng=leng, dt=dt,
            **start,
        )

        sig = get_tides(opts)        # (3, 3, leng) stress tensor

        # Flatten to 6 independent components: EE, NN, NE, EZ, NZ, ZZ
        outsig = np.column_stack([
            sig[0, 0, :],   # EE
            sig[1, 1, :],   # NN
            sig[0, 1, :],   # NE
            sig[0, 2, :],   # EZ
            sig[1, 2, :],   # NZ
            sig[2, 2, :],   # ZZ
        ])

        out_file = f'mtj_{fam}.dat'
        lame_out = lame
        header = (
            f'MTJ LFE tidal stress  |  family={fam}\n'
            f'lat={lat:.6f}  lon={lon:.6f}  depth={dep:.4f} km\n'
            f'start={start["year"]}-{start["month"]:02d}-{start["day"]:02d}T'
            f'{start["hr"]:02d}:{start["minute"]:02d}:{start["sec"]:02d}  '
            f'dt={dt}s  nsamples={leng}\n'
            f'lame: mu={lame_out["mu"]:.3e}  lambda={lame_out["lambda"]:.3e}  '
            f'nu={lame_out["nu"]:.4f}  G={lame_out["G"]:.3e}  E={lame_out["E"]:.3e}\n'
            f'world_model={world_mod}  local_model={local_mod}\n'
            f'polygon={os.path.basename(poly_file)}\n'
            f'green_function={os.path.basename(green_path)}\n'
            f'columns: EE  NN  NE  EZ  NZ  ZZ  [Pa]'
        )
        np.savetxt(out_file, outsig, header=header)
        print(f'Wrote {out_file}  ({outsig.shape[0]} samples)')


# ============================================================================
# Tidal stress tensor
# ============================================================================

def get_tides(o):
    """
    Compute the full 3×3 tidal stress tensor time series at a station.

    Parameters
    ----------
    o : dict with keys:
        lat, lon, dep         – station position (depth in km)
        year, month, day,
        hr, minute, sec       – start time
        dt                    – sample interval [s]
        leng                  – number of samples
        darwin_symbols        – list of tidal constituents, e.g. ['m2', 'k1', ...]
        world_mod             – suffix for the global tide model files
        local_mod             – suffix (including .txt) for the regional model files
        poly_file             – path to the polygon file (west coast USA)
        green_path            – path to the depth-specific Green's function file
        lame                  – dict from lame_params()

    Returns
    -------
    sig : (3, 3, leng) float array
        Tidal stress tensor [Pa] at each time step.
        Convention: [E, N, Z] components.
    """
    # ── Build station ────────────────────────────────────────────────────────
    station  = spotl.make_station('station', lat=o['lat'], long=o['lon'], height=0.0)
    poly_wc  = spotl.read_polygon_file(o['poly_file'])
    green    = spotl.read_greens_function_file(o['green_path'])

    # ── Load tides: combine global (outside polygon) + regional (inside polygon)
    load_tides = []
    for darwin in o['darwin_symbols']:
        # Global model for region EXCLUDING the west coast polygon
        tm_world = spotl.read_tide_model_file(
            os.path.join(SPOTL_ROOT, 'tidmod', f'{darwin}{o["world_mod"]}'))
        lt_world = spotl.nloadf(
            station, tm_world, green, modo='l',
            polygon_exclude=poly_wc)

        # Regional model for region INSIDE the west coast polygon
        tm_local = spotl.read_tide_model_file(
            os.path.join(SPOTL_ROOT, 'tidmod', f'{darwin}{o["local_mod"]}'))
        lt_local = spotl.nloadf(
            station, tm_local, green, modo='l',
            polygon_include=poly_wc)

        load_tides.extend(lt_world)
        load_tides.extend(lt_local)

    load_tides = spotl.combine_tide_struct(*load_tides)

    # ── Strain time series ───────────────────────────────────────────────────
    start_time = [o['year'], o['month'], o['day'], o['hr'], o['minute'], o['sec']]

    # Load strain: 6 columns per station = [EE, NN, NE, EZ, NZ, ZZ]
    load_strain = spotl.hartid(
        load_tides, 'strain',
        n_terms=o['leng'], sample_interval=o['dt'],
        start_time=start_time, time_format='ymdhms',
    )

    # Earth (body) tide strain: 3 columns per station = [EE, NN, NE]
    body_tides = spotl.compute_earth_tide(load_tides)
    body_strain = spotl.hartid(
        body_tides, 'strain',
        n_terms=o['leng'], sample_interval=o['dt'],
        start_time=start_time, time_format='ymdhms',
    )

    # Free-surface BC: σ_ZZ = 0 → ε_ZZ = -ν/(1-ν) * (ε_EE + ε_NN)
    nu   = o['lame']['nu']
    ezz  = -nu / (1 - nu) * (body_strain[:, 0] + body_strain[:, 1])
    body_strain = np.hstack([body_strain, ezz[:, np.newaxis]])
    # body_strain columns: [EE, NN, NE, ZZ]

    # ── Strain → stress (vectorized) ─────────────────────────────────────────
    G   = o['lame']['G']
    lam = o['lame']['lambda']
    leng = o['leng']
    s = 1e-9  # nanostrain → dimensionless

    # Body tide trace: EE + NN + ZZ
    tr_b = s * (body_strain[:, 0] + body_strain[:, 1] + body_strain[:, 3])
    bEE = lam*tr_b + 2*G*s*body_strain[:, 0]
    bNN = lam*tr_b + 2*G*s*body_strain[:, 1]
    bZZ = lam*tr_b + 2*G*s*body_strain[:, 3]
    bNE = 2*G*s*body_strain[:, 2]
    bEZ = np.zeros(leng)
    bNZ = np.zeros(leng)

    # Load tide trace: EE + NN + ZZ
    tr_l = s * (load_strain[:, 0] + load_strain[:, 1] + load_strain[:, 5])
    lEE = lam*tr_l + 2*G*s*load_strain[:, 0]
    lNN = lam*tr_l + 2*G*s*load_strain[:, 1]
    lZZ = lam*tr_l + 2*G*s*load_strain[:, 5]
    lNE = 2*G*s*load_strain[:, 2]
    lEZ = 2*G*s*load_strain[:, 3]
    lNZ = 2*G*s*load_strain[:, 4]

    sig = np.zeros((3, 3, leng))
    sig[0, 0, :] = bEE + lEE
    sig[1, 1, :] = bNN + lNN
    sig[2, 2, :] = bZZ + lZZ
    sig[0, 1, :] = sig[1, 0, :] = bNE + lNE
    sig[0, 2, :] = sig[2, 0, :] = bEZ + lEZ
    sig[1, 2, :] = sig[2, 1, :] = bNZ + lNZ

    return sig


# ============================================================================
# Fault geometry  (Aki & Richards convention)
# ============================================================================

def akirich(strike, dip, rake):
    """
    Convert fault geometry to normal and slip unit vectors.

    Convention: x=East, y=North, z=Up  (flipped from A&R p.108 so x=E, y=N, z=Up).

    Parameters
    ----------
    strike : float  Degrees clockwise from North
    dip    : float  Dip angle [degrees]
    rake   : float  Rake angle [degrees]: 0=left-lateral, 90=thrust,
                    -90=normal, 180=right-lateral

    Returns
    -------
    n : (3,) float  Fault-plane normal unit vector  [E, N, Z]
    s : (3,) float  Slip unit vector                [E, N, Z]
    """
    s_rad = np.radians(strike)
    d_rad = np.radians(dip)
    r_rad = np.radians(rake)

    n = np.array([
         np.sin(d_rad) * np.cos(s_rad),
        -np.sin(d_rad) * np.sin(s_rad),
         np.cos(d_rad),
    ])

    s = np.array([
        np.cos(r_rad) * np.sin(s_rad) - np.cos(d_rad) * np.sin(r_rad) * np.cos(s_rad),
        np.cos(r_rad) * np.cos(s_rad) + np.cos(d_rad) * np.sin(r_rad) * np.sin(s_rad),
        np.sin(r_rad) * np.sin(d_rad),
    ])

    return n, s


# ============================================================================
# Depth-specific Green's function
# ============================================================================

_BASE_GREEN = os.path.join(SPOTL_ROOT, 'green', _EARTH_MODEL_FILES[EARTH_MODEL])


def greens_func(depth_km, lame, out_dir):
    """
    Return path to the depth-specific Green's function, generating it if needed.

    Uses the Boussinesq half-space solution (Malvern 1969) ported from
    greens_func.m.  The file is generated once and cached in out_dir.

    Parameters
    ----------
    depth_km : float  Receiver depth below surface [km]
    lame     : dict   Output of lame_params()
    out_dir  : str    Directory to write / find the file

    Returns
    -------
    path : str  Full path to the generated Green's function file
    """
    return _greens_func(depth_km, lame,
                        out_dir=out_dir,
                        base_green_path=_BASE_GREEN)


# ============================================================================

if __name__ == '__main__':
    run_all()
