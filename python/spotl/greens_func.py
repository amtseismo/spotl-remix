"""
greens_func.py  –  Python port of greens_func.m

Generates depth-specific SPOTL Green's function files for a buried receiver
using Boussinesq's (1885) half-space solution (from Malvern 1969).

The output file (green.bou.<depth_km>) has 9 columns:
  1  u           – radial displacement          (from base surface green)
  2  v           – tangential displacement       (from base surface green)
  3  gravity     – gravity loading GF            (from base surface green)
  4  tilt        – tilt loading GF               (from base surface green)
  5  e_rr        – Boussinesq radial-radial strain (sections 1-2 only)
  6  e_tt        – Boussinesq tangential strain   (sections 1-2 only)
  7  potential   – potential height GF            (from base surface green)
  8  e_zz        – Boussinesq vertical-vertical   (sections 1-2 only)
  9  e_rz        – Boussinesq radial-vertical     (sections 1-2 only)
"""

import os
import numpy as np


def greens_func(depth_km, lame, out_dir, base_green_path):
    """
    Generate (or find) a depth-specific Green's function file.

    Parameters
    ----------
    depth_km       : float  Receiver depth below surface [km]
    lame           : dict   Output of lame_params() — needs keys G, E, nu
    out_dir        : str    Directory to write the output file
    base_green_path: str    Path to the base surface Green's function file
                            (e.g. 'green.gbcont.wef.p01.cm')

    Returns
    -------
    path : str  Full path to the generated file
    """
    # Include the base model name in the cache filename so switching Earth
    # models automatically picks up a fresh file (e.g. green.bou.22.gbaver).
    base_tag = os.path.splitext(os.path.basename(base_green_path))[0]
    # Shorten to the model key (gbaver, gbocen, gbcont, …)
    for key in ('gbaver', 'gbocen', 'gbcont'):
        if key in base_tag:
            base_tag = key
            break
    path = os.path.join(out_dir, f'green.bou.{depth_km:g}.{base_tag}')

    print(f'Generating {path} ...')
    _compute_and_write(depth_km, lame, base_green_path, path)
    print(f'  done.')
    return path


def _load_base_green(path):
    """
    Load the base (surface) Green's function into a (438, 7) array.

    Supports two formats:
      • Plain matrix  — MATLAB's bare 'green' file (no header, 438×7 floats).
        Detected when the first non-empty line starts with a digit or '-'.
      • SPOTL section format — green.gbaver.wef.p01.cm etc., with section
        header lines like ' 7 1   4  98 …'.
    """
    with open(path, 'r') as fh:
        first = ''
        for line in fh:
            stripped = line.strip()
            if stripped:
                first = stripped
                break

    # Plain matrix: first token is a number (possibly negative)
    try:
        float(first.split()[0])
        is_plain = True
    except (ValueError, IndexError):
        is_plain = False

    if is_plain:
        return np.loadtxt(path)   # (438, 7)

    # SPOTL section-header format
    from .read_files import read_greens_function_file
    secs = read_greens_function_file(path)
    n_total = sum(s['ngr'] for s in secs)
    base = np.zeros((n_total, 7))
    row = 0
    for sec in secs:
        n = sec['ngr']
        base[row:row+n, :] = sec['data']
        row += n
    return base


def _compute_and_write(depth_km, lame, base_green_path, out_path):
    """Core computation — Boussinesq + SPOTL normalisation + file write."""

    # ── Elastic constants ────────────────────────────────────────────────────
    nu  = lame['nu']
    G   = lame['G']
    E   = lame['E']

    # ── Distance grids (degrees), same as MATLAB ─────────────────────────────
    ds1 = np.arange(0.025, 0.995 + 0.005, 0.01)   # 98 pts, fine
    ds2 = np.arange(1.05,  9.95  + 0.05,  0.10)   # 90 pts, fine
    ds3 = np.arange(10.25, 89.75 + 0.25,  0.50)   # 160 pts, coarse
    ds4 = np.arange(90.5,  179.5 + 0.5,   1.00)   # 90 pts, coarse
    ds  = np.concatenate([ds1, ds2, ds3, ds4])     # 438 pts total

    # ── Corresponding width (spc) per point ──────────────────────────────────
    del_width = np.concatenate([
        np.full(len(ds1), 0.01),
        np.full(len(ds2), 0.10),
        np.full(len(ds3), 0.50),
        np.full(len(ds4), 1.00),
    ])

    # ── Boussinesq half-space solution ───────────────────────────────────────
    a     = 6_371_136.0   # Earth radius [m]
    g_acc = 9.81           # surface gravity [m/s²]
    P     = 1.0 * g_acc    # unit surface load [N/m²]  (1 kg/m² × g)
    z     = depth_km * 1000.0  # depth [m]

    n_pts = len(ds)
    bous = np.zeros((n_pts, 4))   # [e_rr, e_tt, e_zz, e_rz]  (before normalisation)

    for j, deg in enumerate(ds):
        delta = deg * np.pi / 180.0
        r     = 111_325.0 * deg         # surface distance [m]  (≈ a·delta)
        R     = np.sqrt(r**2 + z**2)

        # ── Boussinesq stress (cylindrical: r, θ, z) ─────────────────────────
        Trr = P / (2*np.pi * R**2) * (
              -3*r**2*z / R**3
              + R*(1 - 2*nu) / (R + z)
        )
        Ttt = P*(1 - 2*nu) / (2*np.pi * R**2) * (z/R - R/(R + z))
        Tzz = -3*P*z**3 / (2*np.pi * R**5)
        Trz = -3*P*r*z**2 / (2*np.pi * R**5)

        # ── Strain (Hooke's law) ──────────────────────────────────────────────
        err = (1/E) * (Trr - nu*(Ttt + Tzz))
        ett = (1/E) * (Ttt - nu*(Trr + Tzz))
        ezz = (1/E) * (Tzz - nu*(Trr + Ttt))
        erz = Trz / (2*G)

        # ── SPOTL normalisation factor  (a·delta)² × 10¹² ──────────────────
        norm = 1e12 * (a * delta)**2

        bous[j, 0] = err * norm   # e_rr
        bous[j, 1] = ett * norm   # e_tt
        bous[j, 2] = ezz * norm   # e_zz
        bous[j, 3] = erz * norm   # e_rz

    # ── Second normalisation: (2 sin(Δ/2) / Δ_rad)² × log-integral factor ──
    K = 1e12
    Gtp = np.zeros((n_pts, 4))
    for i in range(n_pts):
        d_rad = ds[i] * np.pi / 180.0
        w_rad = del_width[i] * np.pi / 180.0
        ring_fac = (2 * np.sin(d_rad * 0.5) / d_rad)**2
        Gtp[i, :] = bous[i, :] / K * ring_fac

    # ── Log-integral (SPOTL ignewt-style) ────────────────────────────────────
    bGF = np.zeros((n_pts, 4))
    for i in range(n_pts):
        D   = ds[i]        * np.pi / 180.0   # distance [rad]
        d   = del_width[i] * np.pi / 180.0   # width [rad]
        # Same factor used for tilt integration in original SPOTL:
        #   log(tan((D+d/2)/4) / tan((D-d/2)/4))
        num = (  np.sin(D/2) * np.cos(d/4)
               + np.cos(D/2) * np.sin(d/4))
        den = (  np.sin(D/2) * np.cos(d/4)
               - np.cos(D/2) * np.sin(d/4))
        fac = np.log(num / den) if den != 0 else 0.0
        bGF[i, :] = Gtp[i, :] * fac

    # ── Load the base surface Green's function ────────────────────────────────
    # Support two formats:
    #   (a) Plain 7-column matrix (MATLAB's 'green' file, loaded via `load green`)
    #       – no header lines, just 438 rows × 7 columns of floats
    #   (b) SPOTL section-header format (green.gbaver.wef.p01.cm etc.)
    base = _load_base_green(base_green_path)
    n_total = len(base)

    # ── Build the 9-column output ─────────────────────────────────────────────
    # Layout (0-indexed):
    #   0  u           radial displacement      – from Earth model (all rows)
    #   1  v           tangential displacement  – from Earth model (all rows)
    #   2  gravity                              – from Earth model (all rows)
    #   3  tilt                                 – from Earth model (all rows)
    #   4  ETT/e_rr    surface strain           – Earth model (far-field, rows 188+)
    #                                             Boussinesq e_rr (near-field, rows 0-187)
    #   5  ELL/e_tt    surface strain           – Earth model (far-field)
    #                                             Boussinesq e_tt (near-field)
    #   6  potential                            – from Earth model (all rows)
    #   7  e_zz        depth-normal strain      – Boussinesq (near-field only; 0 elsewhere)
    #   8  e_rz        depth-shear strain       – Boussinesq (near-field only; 0 elsewhere)
    #
    # This matches the original intent of SPOTL's makegreen (see commented-out line
    # in greens_func.m): Farrell real-Earth values for far-field surface strain,
    # Boussinesq correction for the depth receiver in the near-field.
    n_fine = len(ds1) + len(ds2)   # 188 rows (sections 1+2: 0.025-9.95°)

    new = np.zeros((n_total, 9))
    new[:, 0:4] = base[:, 0:4]         # u, v, grav, tilt – real Earth model (all rows)
    new[:n_fine, 4] = bGF[:n_fine, 0]  # ETT – Boussinesq near-field only; zero far-field
    new[:n_fine, 5] = bGF[:n_fine, 1]  # ELL – Boussinesq near-field only; zero far-field
    new[:, 6]        = base[:, 6]       # potential – real Earth model (all rows)
    new[:n_fine, 7]  = bGF[:n_fine, 2]  # e_zz – Boussinesq near-field only
    new[:n_fine, 8]  = bGF[:n_fine, 3]  # e_rz – Boussinesq near-field only

    # ── Write SPOTL-format file ───────────────────────────────────────────────
    section_defs = [
        (ds1, 'F'), (ds2, 'F'), (ds3, 'C'), (ds4, 'C')
    ]

    with open(out_path, 'w') as fid:
        fid.write(f'HALF SPACE GREENS FUNCTION {depth_km:g} KM DEPTH\n')

        row_start = 0
        for sec_num, (ds_sec, fingrd) in enumerate(section_defs, start=1):
            n   = len(ds_sec)
            rin  = ds_sec[0]
            rout = ds_sec[-1]
            spc  = ds_sec[1] - ds_sec[0] if len(ds_sec) > 1 else ds_sec[0]

            fid.write(f' 9 {sec_num}   4 {n:4d}  {rin:.4f}  {rout:.4f}  '
                      f'{spc:.4f} {fingrd}\n')

            for i in range(n):
                vals = new[row_start + i, :]
                line = ''.join(f' {v:13.6e}' for v in vals)
                fid.write(line + '\n')

            row_start += n
