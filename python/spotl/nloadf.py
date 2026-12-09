"""
nloadf.py - Ocean tidal loading computation.

Python equivalent of nloadf.m (originally from Duncan Agnew's FORTRAN SPOTL).

Main function: nloadf()
"""

import numpy as np
import warnings
import copy
from scipy.interpolate import CubicSpline

from .structures import TideEntry
from .station import Station
from .read_files import read_greens_function_file, read_tide_model_file, read_polygon_file
from .tide_model_lookup import tide_model_lookup
from .combine import combine_tide_struct


def nloadf(station, tide_file, green_file, modo='g',
           polygon=None, polygon_include=None, polygon_exclude=None,
           override_lndsea=False, override_coarse=False,
           range_grid_factor=1.0, angle_grid_factor=1.0, grid_factor=None,
           point_source=None, seek_polygon=False,
           show_plot=False):
    """
    Compute ocean tidal loading at one or more stations.

    Parameters
    ----------
    station       : Station  Geographic position(s).
    tide_file     : str, dict, or list  Tide model file(s) or loaded model(s).
    green_file    : str or list  Green's function file or loaded structure.
    modo          : str  'l' (Local) or 'g' (Greenwich) phase.
    polygon       : str or dict  Polygon file / structure for masking.
    polygon_include : str or dict  Polygon with include default.
    polygon_exclude : str or dict  Polygon with exclude default.
    override_lndsea : bool  Skip land/sea filter.
    override_coarse : bool  Force fine-grid lookup everywhere.
    range_grid_factor  : float  Oversample the radial integration grid.
    angle_grid_factor  : float  Oversample the azimuth grid.
    grid_factor     : float  Set both range and angle factor simultaneously.
    point_source    : dict or None  Special point-source run mode.
    seek_polygon    : bool  Only integrate within the polygon (memory saver).
    show_plot       : bool  Plot the integration points (requires matplotlib).

    Returns
    -------
    list of TideEntry with Type='LoadTide'
    """
    if grid_factor is not None:
        range_grid_factor = grid_factor
        angle_grid_factor = grid_factor

    # --- Load models and greens functions ---
    tide_models = read_tide_model_file(tide_file)
    green_list  = read_greens_function_file(green_file)

    # Validate station
    if not isinstance(station, Station) or not hasattr(station, 'Lat'):
        raise TypeError("station must be a Station object")
    if modo.lower() not in ('l', 'g'):
        raise ValueError("modo must be 'l' (local) or 'g' (Greenwich)")

    # --- Read polygon ---
    poly = read_polygon_file(None)
    if polygon is not None:
        poly = read_polygon_file(polygon)
    elif polygon_include is not None:
        poly = read_polygon_file(polygon_include)
        poly['default'] = '+'
    elif polygon_exclude is not None:
        poly = read_polygon_file(polygon_exclude)
        poly['default'] = '-'

    if seek_polygon and poly['default'] != '+':
        raise ValueError(
            "seek_polygon requires a polygon with include default ('+')")

    # --- Recurse over multiple tide models ---
    if len(tide_models) > 1:
        sub_results = []
        for tm in tide_models:
            sub = nloadf(station, tm, green_list, modo,
                         polygon=poly,
                         override_lndsea=override_lndsea,
                         override_coarse=override_coarse,
                         range_grid_factor=range_grid_factor,
                         angle_grid_factor=angle_grid_factor,
                         point_source=point_source,
                         seek_polygon=seek_polygon)
            sub_results.extend(sub)
        return combine_tide_struct(*sub_results)

    tide_model = tide_models[0]

    # --- Parse Green's function data ---
    n_green_total = sum(g['ngr'] for g in green_list)
    green_del   = np.zeros(n_green_total)
    green_width = np.zeros(n_green_total)
    n_cols      = green_list[0]['ngreen']   # 7 for standard files, 9 for depth-specific
    green_data  = np.zeros((n_green_total, n_cols))
    green_fine  = np.zeros(n_green_total, dtype=bool)

    i_gr = 0
    for g in green_list:
        idx = slice(i_gr, i_gr + g['ngr'])
        green_del[idx]   = np.arange(g['rin'], g['rout'] + g['spc'] / 2, g['spc'])
        green_width[idx] = g['spc']
        green_data[idx]  = g['data'] / (g['spc'] * np.pi / 180)
        green_fine[idx]  = (g['fingrd'].upper() == 'F')
        i_gr += g['ngr']

    sort_idx    = np.argsort(green_del)
    green_del   = green_del[sort_idx]
    green_width = green_width[sort_idx]
    green_data  = green_data[sort_idx]
    green_fine  = green_fine[sort_idx]

    if override_coarse:
        green_fine[:] = True

    # --- Resample radial grid if requested ---
    if range_grid_factor != 1.0 and point_source is None:
        g_lower = green_del - 0.5 * green_width
        g_upper = green_del + 0.5 * green_width
        g_bound = np.unique(np.round(
            np.concatenate([g_lower, g_upper]), 8))

        x_old = np.linspace(0, 1, len(g_bound))
        x_new = np.linspace(0, 1, int(round(len(g_bound) * range_grid_factor)))
        g_bound_new = np.interp(x_new, x_old, g_bound)

        green_width  = np.diff(g_bound_new)
        green_del    = (g_bound_new[:-1] + g_bound_new[1:]) / 2
        green_data   = np.column_stack([
            CubicSpline(green_del, green_data[:, c])(green_del)
            for c in range(7)])
        green_fine   = np.round(np.interp(green_del,
                                          sort_idx.astype(float),
                                          green_fine.astype(float))).astype(bool)

    lat    = station.Lat.ravel()
    long   = station.Long.ravel()
    height = station.Height.ravel()
    N      = len(lat)

    r_lat  = lat  * np.pi / 180
    r_long = long * np.pi / 180

    # Station co-latitude terms
    ct = np.cos((90 - lat) * np.pi / 180)
    st = np.sin((90 - lat) * np.pi / 180)
    rho = 1.025e3  # sea water density [kg/m^3]

    gParam = _construct_gf_params(height, ct)

    # --- Seek polygon boundaries ---
    az_bounds = np.array([0, 2 * np.pi])
    if seek_polygon and len(poly.get('points', [])):
        from .utils import r_theta_boundary
        b_del, b_phi = r_theta_boundary(lat, long, poly)
        az_bounds = np.array([b_phi.min(), b_phi.max()]) * np.pi / 180
        del_min, del_max = b_del.min(), b_del.max()
        in_range = (green_del >= del_min) & (green_del <= del_max)
        green_del   = green_del[in_range]
        green_width = green_width[in_range]
        green_data  = green_data[in_range]
        green_fine  = green_fine[in_range]

    N_green = len(green_del)
    del_r   = green_del * np.pi / 180
    width_r = green_width * np.pi / 180
    cd      = np.cos(del_r)
    sd      = np.sin(del_r)

    use_lndsea = not override_lndsea

    # Zero-depth correction for submerged stations
    grav0 = np.zeros(N, dtype=complex)
    below = height < 0
    if below.any() and point_source is None:
        amp_sub = rho * tide_model_lookup(
            tide_model, lat[below], long[below],
            fingrd='f', polygon=poly, use_lndsea=use_lndsea)
        gf0, _, _ = _integrated_gf(del_r[0], 2 * del_r[0], gParam)
        grav0[below] = 2 * np.pi * amp_sub * gf0[below]

    # Pre-compute integrated Green's functions for each ring
    grav_gf = np.zeros((N, N_green))
    tilt_gf = np.zeros((N, N_green))
    pot_gf  = np.zeros((N, N_green))
    for ii in range(N_green):
        g_ii, t_ii, p_ii = _integrated_gf(del_r[ii], width_r[ii], gParam)
        grav_gf[:, ii] = g_ii
        tilt_gf[:, ii] = t_ii
        pot_gf[:, ii]  = p_ii

    # Add Green's function tabulated data.
    # MATLAB convention: greenData = data / (spc*pi/180), then greenData * (greenWidth*pi/180)
    # Net result: greenData[:,k] * width_rad = data[:,k]  (the pi/180 factors cancel).
    # So all tabulated contributions are simply the original data[:,k] values.
    u_arr   = green_data[:, 0] * width_r  # horizontal displ (u)
    v_arr   = green_data[:, 1] * width_r  # horizontal displ (v)
    g_arr   = grav_gf + (green_data[:, 2] * width_r)[np.newaxis, :]  # gravity
    t_arr   = tilt_gf + (green_data[:, 3] * width_r)[np.newaxis, :]  # tilt (near-field + tabulated)
    # Potential height is column 6 in standard 7-col files; may not exist in depth files
    pot_col = 6 if n_cols > 6 else None
    p_arr   = (pot_gf + (green_data[:, pot_col] * width_r)[np.newaxis, :]
               if pot_col is not None else pot_gf)
    ett_arr = green_data[:, 4] * width_r  # strain tensor ETT
    ell_arr = green_data[:, 5] * width_r  # strain tensor ELL

    # Number of azimuthal points per ring
    n_az_whole = np.maximum(np.floor(360 * sd).astype(int), 1)
    close_mask = (del_r < np.pi / 2) & (n_az_whole < 150)
    n_az_whole[close_mask] = 150
    n_az_whole = np.maximum(np.ceil(n_az_whole * angle_grid_factor).astype(int), 1)
    n_az_num   = np.ceil(n_az_whole * np.diff(az_bounds)[0] / (2 * np.pi)).astype(int)
    n_az_num   = np.maximum(n_az_num, 1)
    max_naz    = int(n_az_num.max())

    # Build azimuth arrays
    step_az_rad = 2 * np.pi / n_az_whole  # (N_green,)
    az_rad = np.full((N_green, max_naz), np.nan)
    for ii in range(N_green):
        tmp = (az_bounds[0]
               + (np.arange(1, n_az_num[ii] + 1) - 0.5) * step_az_rad[ii])
        az_rad[ii, :n_az_num[ii]] = tmp

    nan_mask = np.isnan(az_rad)
    az_rad[nan_mask] = 0.0

    caz = np.cos(az_rad)
    saz = np.sin(az_rad)

    # --- Build lat/lon for all ring points, all stations ---
    # Shape: (N_green * N, max_naz)
    NPC = N_green * N
    cb_all    = np.zeros((NPC, max_naz))
    rlong_all = np.zeros((NPC, max_naz))
    green_map = np.zeros(NPC, dtype=int)

    i_pc = 0
    for ig in range(N_green):
        for jp in range(N):
            n_az = n_az_num[ig]
            green_map[i_pc] = ig
            cb = (cd[ig] * ct[jp]
                  + sd[ig] * st[jp] * caz[ig, :n_az])
            cb = np.clip(cb, -1, 1)
            cb_all[i_pc, :n_az] = cb
            sb = np.sqrt(np.maximum(1 - cb**2, 0))
            sig = sb > 1e-3
            if sig.any():
                sg = sd[ig] * saz[ig, :n_az][sig] / sb[sig]
                cg = ((st[jp] * cd[ig]
                       - sd[ig] * ct[jp] * caz[ig, :n_az][sig]) / sb[sig])
                rlong_all[i_pc, :n_az][sig] = long[jp] + np.arctan2(sg, cg) * 180 / np.pi
            i_pc += 1

    r_lat_all  = 90 - np.arccos(cb_all) * 180 / np.pi
    rlong_all  = rlong_all % 360

    # Amplitude lookups
    amp_all = np.zeros((NPC, max_naz), dtype=complex)
    fine_flag = green_fine[green_map]  # (NPC,)
    sel_fine   = fine_flag
    sel_coarse = ~fine_flag

    if sel_fine.any():
        rows, cols = np.where(np.column_stack([sel_fine] * max_naz)
                               .reshape(NPC, max_naz))
        amp_all[rows, cols] = rho * tide_model_lookup(
            tide_model, r_lat_all[rows, cols], rlong_all[rows, cols],
            fingrd='f', polygon=poly, use_lndsea=use_lndsea)
    if sel_coarse.any():
        rows, cols = np.where(np.column_stack([sel_coarse] * max_naz)
                               .reshape(NPC, max_naz))
        amp_all[rows, cols] = rho * tide_model_lookup(
            tide_model, r_lat_all[rows, cols], rlong_all[rows, cols],
            fingrd='c', polygon=poly, use_lndsea=False)

    # Zero out NaN-padded azimuths
    nan_map = nan_mask[green_map]  # (NPC, max_naz)
    amp_all[nan_map] = 0.0

    # Azimuthal summation weights
    gm = green_map  # shorthand
    step_rep  = step_az_rad[gm]      # (NPC,)
    sin_step  = np.sin(step_rep)
    cos_step  = np.cos(step_rep)
    step_fac  = 2 * np.sin(step_rep / 2)
    caz_rep   = caz[gm]              # (NPC, max_naz)
    saz_rep   = saz[gm]

    # Azimuthal sums — matches MATLAB "Amanda edit" nloadf.m exactly:
    # ampLookupStep   = stepfactor * sum(amp)              → ZZ
    # ampLookupCos    = stepfactor * sum(amp*cos)          → tilt N, disp v, NZ
    # ampLookupSin    = stepfactor * sum(amp*sin)          → tilt E, disp v, EZ
    # ampLookupCos2   = stepfactor * sum(amp*cos²)         → surface NS/EW
    # ampLookupSin2   = stepfactor * sum(amp*sin²)         → surface NS/EW
    # ampLookupSinCos = stepfactor * sum(amp*sin*cos)      → surface NE
    # ampLookupSum    = step_az   * sum(amp)               → grav, pot, disp u
    amp_sum     = amp_all.sum(axis=1) * step_rep           # step_az × Σ amp
    amp_step    = step_fac * amp_all.sum(axis=1)           # 2sin(Δaz/2) × Σ amp  (ZZ)
    amp_cos     = step_fac * (amp_all * caz_rep).sum(axis=1)
    amp_sin     = step_fac * (amp_all * saz_rep).sum(axis=1)
    amp_cos2    = step_fac * (amp_all * caz_rep**2).sum(axis=1)
    amp_sin2    = step_fac * (amp_all * saz_rep**2).sum(axis=1)
    amp_sincos  = step_fac * (amp_all * caz_rep * saz_rep).sum(axis=1)

    # Reshape to (N, N_green) for Green's function summation
    def _rs(a):
        # Flat index k = ig*N + jp (C-order iGreen outer, jPoint inner,
        # matching MATLAB's column-major reshape(a, N, NGreen))
        return a.reshape(N_green, N).T  # (N, N_green)

    amp_sum_m    = _rs(amp_sum)
    amp_step_m   = _rs(amp_step)
    amp_cos_m    = _rs(amp_cos)
    amp_sin_m    = _rs(amp_sin)
    amp_cos2_m   = _rs(amp_cos2)
    amp_sin2_m   = _rs(amp_sin2)
    amp_sincos_m = _rs(amp_sincos)

    # Sum over Green's function rings
    disp_var = np.zeros((N, 3), dtype=complex)
    disp_var[:, 0] = amp_sum_m @ u_arr
    disp_var[:, 1] = amp_cos_m @ v_arr
    disp_var[:, 2] = amp_sin_m @ v_arr

    grav  = grav0 + (g_arr * amp_sum_m).sum(axis=1)
    pothi = (p_arr * amp_sum_m).sum(axis=1)

    tilt      = np.zeros((N, 2), dtype=complex)
    tilt[:, 0] = (t_arr * amp_cos_m).sum(axis=1)
    tilt[:, 1] = (t_arr * amp_sin_m).sum(axis=1)

    # Surface strain — MATLAB "Amanda edit" formula (elt=0 since no cross-tilt term):
    # NS = ampCos2*ett + ampSin2*ell
    # EW = ampSin2*ett + ampCos2*ell
    # NE = ampSinCos*(ett-ell)
    strain      = np.zeros((N, 3), dtype=complex)
    strain[:, 0] = (amp_cos2_m * ett_arr + amp_sin2_m * ell_arr).sum(axis=1)   # NS (NN)
    strain[:, 1] = (amp_sin2_m * ett_arr + amp_cos2_m * ell_arr).sum(axis=1)   # EW (EE)
    strain[:, 2] = (amp_sincos_m * (ett_arr - ell_arr)).sum(axis=1)             # NE

    # Depth-specific Green's functions (cols 7-8): e_zz and e_rz
    # MATLAB: NZ=ampCos*etz, EZ=ampSin*etz, ZZ=ampStep*ezz  (elz=0)
    has_depth_gf = (n_cols >= 9)
    if has_depth_gf:
        ezz_arr = green_data[:, 7] * width_r
        erz_arr = green_data[:, 8] * width_r
        strain_3d = np.zeros((N, 3), dtype=complex)
        strain_3d[:, 0] = (amp_cos_m  * erz_arr).sum(axis=1)   # NZ (cos → North)
        strain_3d[:, 1] = (amp_sin_m  * erz_arr).sum(axis=1)   # EZ (sin → East)
        strain_3d[:, 2] = (amp_step_m * ezz_arr).sum(axis=1)   # ZZ (symmetric)

    # Phase convention
    to_local_phase = long * tide_model['DoodsonNum'][0] * np.pi / 180
    to_local = np.cos(to_local_phase) + 1j * np.sin(to_local_phase)
    phase_str = 'Local'
    if modo.lower() == 'g':
        to_local = np.ones(N, dtype=complex)
        phase_str = 'Greenwich'

    # Units and orientation — matches MATLAB lodout.f convention
    tl  = to_local
    tl3 = tl[:, np.newaxis]
    grav     = np.conj(tl * 1e8 * grav)
    pothi    = np.conj(1e3 * tl * pothi)
    disp_var = np.conj(-1e3 * tl3 * disp_var[:, [2, 1, 0]])
    disp_var[:, 2] *= -1
    tilt     = np.conj(1e9 * tl3 * tilt[:, [1, 0]])
    # Surface strain reorder [NS, EW, NE] → [EE, NN, NE]  (MATLAB [:,2,1,3])
    strain   = np.conj(1e9 * tl3 * strain[:, [1, 0, 2]])

    # Depth strain: [NZ, EZ, ZZ] → reorder to [EZ, NZ, ZZ] (MATLAB [:,5,4,6])
    # Final output: [EE, NN, NE, EZ, NZ, ZZ]
    if has_depth_gf:
        strain_3d = np.conj(1e9 * tl3 * strain_3d[:, [1, 0, 2]])   # [EZ, NZ, ZZ]
        strain = np.hstack([strain, strain_3d])

    output = TideEntry(
        Station=station,
        Type='LoadTide',
        Phase=phase_str,
        Info={
            'GreenFile': green_list[0]['filename'],
            'TideModel': tide_model['file'],
            'PolyFile':  poly['file'],
            'PInclude':  poly['default'],
            'Phase':     phase_str,
            'OverrideLndSea': override_lndsea,
            'OverrideCourse': override_coarse,
            'PhiResolution':  angle_grid_factor,
            'DelResolution':  range_grid_factor,
        },
        Darwin=tide_model['Darwin'],
        DoodsonNum=tide_model['DoodsonNum'],
        gravLoadTide=grav,
        potentialHeight=pothi,
        displacement=disp_var,
        tilt=tilt,
        strain=strain,
    )
    return [output]


# ---------------------------------------------------------------------------
# Green's function parameter construction
# ---------------------------------------------------------------------------

def _construct_gf_params(height, ct):
    """
    Pre-compute station-dependent parameters for the near-field GF correction.

    Translated from constructGFParams() in nloadf.m (originally ignewt.f).

    Parameters
    ----------
    height : (N,) array  Station height above ellipsoid [m]
    ct     : (N,) array  cos(co-latitude) = sin(latitude)

    Returns dict with fields: N, eps, eps1, eps2, eps3, G2, localg, em, a, plc, Gn
    """
    height = np.atleast_1d(np.asarray(height, dtype=float))
    ct     = np.atleast_1d(np.asarray(ct,     dtype=float))
    N = len(height)

    a   = 6.371e6     # Earth mean radius [m]
    Gn  = 6.67e-11    # gravitational constant [m³/(kg·s²)]  — scalar

    # Partial height corrections (from ignewt.f)
    eps  = height / a             # h/a ~ 0.00026 for h=1655 m
    eps1 = 1.0 + eps              # ~1.00026
    eps2 = eps**2                 # ~6.8e-8
    eps3 = 2.0 * eps1**2          # ~2.0001

    # G2 varies slightly with height
    G2 = 2.0 * Gn / (1.0 + 1.5 * eps)   # (N,) array

    # Local gravity (Somigliana formula + free-air correction)
    local_g = (9.7803327 * (1.0 + 0.005279 * ct**2) - 3.08e-6 * height)

    em  = Gn / local_g   # (N,) array
    plc = 4.0 * a * em   # (N,) array

    return {
        'N':      N,
        'eps':    eps,
        'eps1':   eps1,
        'eps2':   eps2,
        'eps3':   eps3,
        'G2':     G2,
        'localg': local_g,
        'em':     em,
        'a':      a,
        'plc':    plc,
        'Gn':     Gn,     # scalar
    }


def _integrated_gf(del_val, stp, g, idx=None):
    """
    Near-field integrated Green's function correction over [del-stp/2, del+stp/2].
    Translated from integratedGreensFunction() in nloadf.m (ignewt.f).

    Parameters
    ----------
    del_val : float  Angular distance from station to ring centre [radians]
    stp     : float  Ring width [radians]
    g       : dict   Output of _construct_gf_params
    idx     : array  Subset of station indices (all if None)

    Returns
    -------
    grav, tilt, pot : each (N,) float
        Near-field gravity, tilt, and potential-height corrections.
        pot is always zero (no near-field potential correction).
    """
    N = g['N']
    if idx is None:
        idx = np.arange(N)

    c1   = np.sin(0.25 * stp)
    sthl = 0.5 * stp

    grav = np.zeros(N)
    tilt = np.zeros(N)
    pot  = np.zeros(N)   # no near-field potential correction

    eps  = g['eps'][idx]
    eps1 = g['eps1'][idx]
    eps2 = g['eps2'][idx]
    eps3 = g['eps3'][idx]
    G2   = g['G2'][idx]
    em   = g['em'][idx]
    Gn   = g['Gn']        # scalar

    if del_val >= 0.05:
        grav[idx] = (-G2 * np.cos(del_val / 2) * c1
                     * (1.0 + eps / (np.cos(sthl) - np.cos(del_val))))
        tilt[idx] = (em * (-2.0 * np.sin(del_val / 2) * c1
                           + np.log(np.tan((del_val + sthl) / 4.0)
                                    / np.tan((del_val - sthl) / 4.0))))
    else:
        # Small-angle approximation  (matches ignewt.f / MATLAB integratedGreensFunction)
        d1 = del_val + stp / 2.0
        d2 = del_val - stp / 2.0
        # Gravity: -Gn*f(d1) + Gn*f(d2)  where f(d) = (eps1*d²-2*eps)/(eps3*sqrt(eps1*d²+eps2))
        denom1 = eps3 * np.sqrt(eps1 * d1**2 + eps2)
        denom2 = eps3 * np.sqrt(eps1 * d2**2 + eps2)
        grav[idx] = (-Gn * (eps1 * d1**2 - 2.0 * eps) / denom1
                     + Gn * (eps1 * d2**2 - 2.0 * eps) / denom2)
        # Tilt: em*(d2/sqrt(eps2+d2²) - d1/sqrt(eps2+d1²) + log(...))
        tilt[idx] = em * (d2 / np.sqrt(eps2 + d2**2) - d1 / np.sqrt(eps2 + d1**2))
        log_arg = ((d1 + np.sqrt(eps2 + d1**2))
                   / (d2 + np.sqrt(eps2 + d2**2)))
        tilt[idx] += em * np.log(log_arg)

    return grav, tilt, pot
