"""
tide_model_lookup.py - Tidal amplitude lookup with bilinear interpolation.

Faithful Python translation of tideModelLookup.m (Charlie Sievers, UNAVCO, 2012).

The tide model stores amplitudes as a 1-D complex array in row-major order:
    index = indLat * NILon + indLong    (indLat 0-based, indLong 1-based)

The bilinear scheme includes special handling for coastal cells where some
of the four neighbours are zero (land / outside model extent).
"""

import numpy as np
import warnings
from .read_files import read_polygon_file


def tide_model_lookup(tide_model, lat, lon,
                      fingrd='f',
                      polygon=None,
                      use_lndsea=True):
    """
    Look up complex tidal amplitude from a SPOTL tide model.

    Parameters
    ----------
    tide_model : dict  (output of read_tide_model_file, single entry)
    lat        : array-like  Geodetic latitude  [degrees]
    lon        : array-like  Longitude           [degrees, any range]
    fingrd     : str  'f' bilinear (default) or 'c' nearest-cell
    polygon    : dict or None  Polygon structure from read_polygon_file.
    use_lndsea : bool  Zero out land points (fine grid only).

    Returns
    -------
    amp : complex ndarray  shape (N,)  Ocean tide amplitude [mm]
    """
    lat = np.atleast_1d(np.asarray(lat, dtype=float)).ravel()
    lon = np.atleast_1d(np.asarray(lon, dtype=float)).ravel()
    if len(lat) != len(lon):
        raise ValueError("lat and lon must have the same length")

    N_points = len(lat)
    amp = np.zeros(N_points, dtype=complex)

    nsew = tide_model['NSEWBoundry']   # [North, South, East, West]
    north, south, east, west = nsew
    ni_lat, ni_lon = int(tide_model['dims'][0]), int(tide_model['dims'][1])
    tideval = tide_model['tideval']     # (NILat*NILon,) complex, 1-indexed in MATLAB

    # Wrap longitudes into the grid's longitude range
    lon_w = lon.copy()
    lon_w = west + (lon_w - west) % 360

    # --- Polygon masking ---
    polygon_keep = np.ones(N_points, dtype=bool)
    if polygon is not None and len(polygon.get('points', [])) >= 2:
        from .utils import is_point_enclosed
        pts = polygon['points']
        # Check with ±360° longitude shifts (handles wrap-around)
        inc_e = is_point_enclosed(np.column_stack([lon_w,       lat]), pts)
        inc_m = is_point_enclosed(np.column_stack([lon_w - 360, lat]), pts)
        inc_p = is_point_enclosed(np.column_stack([lon_w + 360, lat]), pts)
        inside = inc_e | inc_m | inc_p
        default = polygon.get('default', '!')
        if default == '-':
            polygon_keep = ~inside
        elif default == '+':
            polygon_keep = inside
        # '!' -> keep all

    if not polygon_keep.any():
        return amp

    idx_keep = np.where(polygon_keep)[0]
    lat_k  = lat[idx_keep]
    lon_k  = lon_w[idx_keep]

    # --- Grid indices ---
    ind_lat, ind_lon, f_lat, f_lon = _get_indices(
        ni_lat, ni_lon, north, south, east, west, lat_k, lon_k)

    # Keep only points within the grid
    in_grid = ((ind_lat > 0) & (ind_lon > 0) &
               (ind_lat <= ni_lat) & (ind_lon <= ni_lon))
    idx_keep = idx_keep[in_grid]
    ind_lat  = ind_lat[in_grid]
    ind_lon  = ind_lon[in_grid]
    f_lat    = f_lat[in_grid]
    f_lon    = f_lon[in_grid]
    lat_k    = lat_k[in_grid]
    lon_k    = lon_k[in_grid]

    if len(idx_keep) == 0:
        return amp

    if fingrd.lower() == 'c':
        # Nearest-cell lookup (coarse, 0-indexed into Python tideval)
        # MATLAB: indLat*NILong + indLong  (indLat 0-based, indLon 1-based)
        py_idx = ind_lat * ni_lon + ind_lon  # 1-based -> subtract 1 for Python...
        # Actually in MATLAB tideval is 1-indexed, indLat is 0-based, indLon is 1-based
        # so MATLAB index = indLat*NILong + indLong = 0-based lat * ncol + 1-based lon
        # In Python (0-based): same formula but tideval[i] is 0-indexed
        # indLat is 0-based, indLon is 1-based, so py_idx - 1 since tideval is 0-indexed
        py_idx = (ind_lat * ni_lon + ind_lon).astype(int)
        # Clamp to valid range
        py_idx = np.clip(py_idx, 1, ni_lat * ni_lon) - 1
        amp[idx_keep] = tideval[py_idx]
        return amp

    # --- Land/sea filter (fine grid) ---
    if use_lndsea:
        try:
            from .lndsea import lndsea as _lndsea
            is_land = _lndsea(lat_k, lon_k)
            ocean_mask = (is_land == 2)
            if not ocean_mask.any():
                return amp
            idx_keep = idx_keep[ocean_mask]
            ind_lat  = ind_lat[ocean_mask]
            ind_lon  = ind_lon[ocean_mask]
            f_lat    = f_lat[ocean_mask]
            f_lon    = f_lon[ocean_mask]
        except (FileNotFoundError, Exception):
            pass  # lndsea data not available; skip filter

    # --- Fine-grid bilinear interpolation ---
    # 4-point neighbourhood:
    #   4   3
    #   1   2
    # ind = ind_lat * ni_lon + ind_lon  (MATLAB 1-based arithmetic)
    d_lat_n = -np.sign(f_lat).astype(int) * ni_lon   # step in lat direction
    d_lon_n =  np.sign(f_lon).astype(int)             # step in lon direction

    f_lat_a = np.abs(f_lat)
    f_lon_a = np.abs(f_lon)

    base_idx = ind_lat * ni_lon + ind_lon  # MATLAB-style 1-based

    sub_idx = np.column_stack([
        base_idx,
        base_idx + d_lat_n,
        base_idx + d_lat_n + d_lon_n,
        base_idx + d_lon_n,
    ]).astype(int)  # shape (M, 4)

    # Clamp out-of-bounds indices (replace with 1 then zero out)
    n_total = ni_lat * ni_lon
    oob = (sub_idx < 1) | (sub_idx > n_total)
    sub_idx_safe = np.where(oob, 1, sub_idx)

    # Fetch values (convert to 0-based Python indexing)
    sub_val = tideval[sub_idx_safe - 1].copy()  # (M, 4)
    sub_val[oob] = 0.0 + 0j

    # --- Special zero-value handling (coastal cells) ---
    sub_val = _fix_zero_neighbors(sub_val)

    # Bilinear weights matching the 4-point layout:
    # col 1: (1-fLat)*(1-fLon)
    # col 2: fLat*(1-fLon)
    # col 3: fLat*fLon
    # col 4: (1-fLat)*fLon
    w1 = (1 - f_lat_a) * (1 - f_lon_a)
    w2 =      f_lat_a  * (1 - f_lon_a)
    w3 =      f_lat_a  *      f_lon_a
    w4 = (1 - f_lat_a) *      f_lon_a

    weights = np.column_stack([w1, w2, w3, w4])
    amp[idx_keep] = (sub_val * weights).sum(axis=1)

    return amp


# ---------------------------------------------------------------------------
# Grid index calculation (translated from getIndeces in tideModelLookup.m)
# ---------------------------------------------------------------------------

def _get_indices(ni_lat, ni_lon, north, south, east, west, lat, lon):
    """
    Return grid indices and fractional offsets.

    indLat : 0-based row index (latitude, counting from north)
    indLon : 1-based column index (longitude, counting from west)
    fLat   : fractional offset in lat direction, range [-.5, .5)
    fLon   : fractional offset in lon direction, range [-.5, .5)
    """
    N = len(lat)
    ind_lat = -np.ones(N, dtype=int)
    ind_lon = -np.ones(N, dtype=int)
    f_lat   = -np.ones(N)
    f_lon   = -np.ones(N)

    # Points within the grid bounds
    in_grid = ((north >= lat) & (south <= lat) &
               (east  >= lon) & (west  <= lon))
    idx = np.where(in_grid)[0]
    if len(idx) == 0:
        return ind_lat, ind_lon, f_lat, f_lon

    # Fractional indices
    X = ni_lon * (lon[idx] - west)  / (east - west)   # 0 .. ni_lon
    Y = ni_lat * (north - lat[idx]) / (north - south)  # 0 .. ni_lat

    ind_lon[idx] = np.floor(X).astype(int) + 1   # 1-based
    ind_lat[idx] = np.floor(Y).astype(int)        # 0-based

    f_lon[idx] = X - ind_lon[idx] + 0.5    # offset: -.5 to +.5
    f_lat[idx] = ind_lat[idx] - Y + 0.5

    return ind_lat, ind_lon, f_lat, f_lon


# ---------------------------------------------------------------------------
# Coastal zero-fill logic (translated from the switch/case in tideModelLookup.m)
# ---------------------------------------------------------------------------

def _fix_zero_neighbors(sub_val):
    """
    For cells where some neighbours are zero (land/outside) but others
    are not, fill the zeros by extrapolation so bilinear interpolation
    produces a sensible result near the coast.

    sub_val : (M, 4) complex array, columns in order [1, 2, 3, 4] where
              the layout is:
                4   3
                1   2
    """
    sub_val = sub_val.copy()
    # 4-bit lineStatus: bit k set iff |sub_val[:,k]| > threshold
    nz = np.abs(sub_val) > 1e-10
    line_status = (nz * np.array([1, 2, 4, 8])).sum(axis=1)  # (M,)

    for case in range(1, 15):   # cases 0 and 15 need nothing
        sel = np.where(line_status == case)[0]
        if len(sel) == 0:
            continue
        v = sub_val[sel]  # (k, 4)
        if   case == 1:   v[:, 1:4] = v[:, [0, 0, 0]]
        elif case == 2:   v[:, [0,2,3]] = v[:, [1,1,1]]
        elif case == 3:   v[:, [3,2]] = v[:, [0,1]]
        elif case == 4:   v[:, [0,1,3]] = v[:, [2,2,2]]
        elif case == 5:   # diagonal: 1 and 3 non-zero
            avg = 0.5 * (v[:, 0] + v[:, 2])
            v[:, 1] = avg;  v[:, 3] = avg
        elif case == 6:   v[:, [3,0]] = v[:, [2,1]]
        elif case == 7:   v[:, 3] = v[:, 0] + v[:, 2] - v[:, 1]
        elif case == 8:   v[:, [0,1,2]] = v[:, [3,3,3]]
        elif case == 9:   v[:, [1,2]] = v[:, [0,3]]
        elif case == 10:  # other diagonal: 2 and 4 non-zero
            avg = 0.5 * (v[:, 1] + v[:, 3])
            v[:, 0] = avg;  v[:, 2] = avg
        elif case == 11:  v[:, 2] = v[:, 3] + v[:, 1] - v[:, 0]
        elif case == 12:  v[:, [0,1]] = v[:, [3,2]]
        elif case == 13:  v[:, 1] = v[:, 0] + v[:, 2] - v[:, 3]
        elif case == 14:  v[:, 0] = v[:, 1] + v[:, 3] - v[:, 2]
        sub_val[sel] = v

    return sub_val
