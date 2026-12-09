"""
utils.py - Date utilities, point-in-polygon, and boundary helpers.

Python equivalents of:
    juliandate.m
    leapyear.m
    isPointInclosed.m
    rThetaBoundry.m
"""

import numpy as np
from datetime import datetime


# ---------------------------------------------------------------------------
# Julian date
# ---------------------------------------------------------------------------

def julian_date(year, month=None, day=None, hour=0, minute=0, second=0):
    """
    Compute Julian date(s).

    Parameters
    ----------
    year  : int or array-like, or list [Y,M,D] or [Y,M,D,H,Mi,S]
    month : int or array-like (optional if year is a sequence)
    day   : int or array-like
    hour, minute, second : optional

    Returns
    -------
    jd : float or ndarray  Julian date(s)
    """
    # Allow year to be a sequence [Y,M,D] or [Y,M,D,H,Mi,S]
    if month is None:
        vec = np.atleast_2d(np.asarray(year, dtype=float))
        if vec.shape[1] >= 6:
            year, month, day = vec[:, 0], vec[:, 1], vec[:, 2]
            hour, minute, second = vec[:, 3], vec[:, 4], vec[:, 5]
        elif vec.shape[1] == 3:
            year, month, day = vec[:, 0], vec[:, 1], vec[:, 2]
            hour = minute = second = np.zeros(len(year))
        else:
            raise ValueError("If month is None, year must be [Y,M,D] or [Y,M,D,H,Mi,S]")
    else:
        year   = np.asarray(year,   dtype=float)
        month  = np.asarray(month,  dtype=float)
        day    = np.asarray(day,    dtype=float)
        hour   = np.asarray(hour,   dtype=float)
        minute = np.asarray(minute, dtype=float)
        second = np.asarray(second, dtype=float)

    year   = year.copy()
    month  = month.copy()

    # January and February belong to the previous year
    mask = month <= 2
    year[mask]  -= 1
    month[mask] += 12

    A = np.floor(year / 100.0)
    B = np.floor(A / 4.0)

    jd = (np.floor(365.25 * (year + 4716.0))
          + np.floor(30.6001 * (month + 1.0))
          + 2.0 - A + B + day - 1524.5
          + (hour + minute / 60.0 + second / 3600.0) / 24.0)

    if jd.ndim == 0:
        return float(jd)
    return jd.squeeze()


# ---------------------------------------------------------------------------
# Leap year
# ---------------------------------------------------------------------------

def leap_year(year):
    """
    Return True where year is a leap year (Gregorian calendar).

    Parameters
    ----------
    year : int or array-like

    Returns
    -------
    bool or ndarray of bool
    """
    year = np.asarray(year)
    result = ((year % 4 == 0) & (year % 100 != 0)) | (year % 400 == 0)
    if result.ndim == 0:
        return bool(result)
    return result


# ---------------------------------------------------------------------------
# Point-in-polygon
# ---------------------------------------------------------------------------

def is_point_enclosed(points, perimeter, basis=None):
    """
    Ray-casting point-in-polygon test.

    Parameters
    ----------
    points    : (N, 2) array  [x, y] of test points
    perimeter : (M, 2) array  [x, y] polygon vertices (need not be closed)
    basis     : (2,) unit vector for the ray direction (random if None)

    Returns
    -------
    enclosed : (N,) bool array, True if inside
    """
    points    = np.atleast_2d(np.asarray(points, dtype=float))
    perimeter = np.atleast_2d(np.asarray(perimeter, dtype=float))

    if points.shape[1] != 2 or perimeter.shape[1] != 2:
        raise ValueError("points and perimeter must be Nx2 arrays")

    max_v = perimeter.max(axis=0)
    min_v = perimeter.min(axis=0)

    N_points = points.shape[0]
    enclosed = np.zeros(N_points, dtype=bool)

    # Quick bounding-box pre-filter
    quick = ((points[:, 0] >= min_v[0]) & (points[:, 0] <= max_v[0]) &
             (points[:, 1] >= min_v[1]) & (points[:, 1] <= max_v[1]))
    idx_pass = np.where(quick)[0]
    if len(idx_pass) == 0:
        return enclosed

    if basis is None:
        rng = np.random.default_rng(42)
        basis = rng.random(2) - 0.5

    basis = basis / np.linalg.norm(basis)

    # Close the perimeter
    perim_closed = np.vstack([perimeter, perimeter[0]])
    M = len(perimeter)

    crosses = np.zeros((len(idx_pass), M), dtype=int)
    for ii in range(M):
        p1 = perim_closed[ii]
        p2 = perim_closed[ii + 1]
        crosses[:, ii] = _does_cross_vectorized(points[idx_pass], p1, p2, basis)

    enclosed[idx_pass] = (crosses.sum(axis=1) % 2) == 1
    return enclosed


def _does_cross_vectorized(r, p1, p2, n):
    """Vectorized ray-segment intersection (linearised form)."""
    dP = p2 - p1
    det = dP[0] * n[1] - dP[1] * n[0]

    if abs(det) < 1e-14:
        return np.zeros(len(r), dtype=int)

    idet = 1.0 / det
    tmp1 = p1[1] * dP[0] - p1[0] * dP[1]
    tmp2 = n[0] * r[:, 1] - n[1] * r[:, 0]

    xi = idet * (n[0] * tmp1 - dP[0] * tmp2)
    yi = idet * (n[1] * tmp1 - dP[1] * tmp2)

    # Parametric position along segment
    dP2 = dP[0]**2 + dP[1]**2
    if dP2 < 1e-30:
        return np.zeros(len(r), dtype=int)
    metric = ((xi - p1[0]) * dP[0] + (yi - p1[1]) * dP[1]) / dP2

    # Must be along the ray (not behind)
    dist_chk = (xi - r[:, 0]) * n[0] + (yi - r[:, 1]) * n[1] >= 0

    inside = (metric >= 0) & (metric < 1) & dist_chk
    return inside.astype(int)


# ---------------------------------------------------------------------------
# Range-azimuth boundary
# ---------------------------------------------------------------------------

def r_theta_boundary(lat, long, polygon):
    """
    Find the range and azimuth boundaries for a sensor relative to a polygon.

    Parameters
    ----------
    lat, long : float or (N,) array  Sensor geodetic latitude/longitude [degrees]
    polygon   : dict with key 'points' (M,2) array [long, lat] of polygon vertices

    Returns
    -------
    boundary_r   : (N, 2)  [min_range, max_range] in degrees
    boundary_phi : (N, 2)  [min_azimuth, max_azimuth] in degrees
    """
    lat  = np.atleast_1d(np.asarray(lat,  dtype=float))
    long = np.atleast_1d(np.asarray(long, dtype=float))
    points = np.asarray(polygon['points'], dtype=float)  # (M, 2) lon/lat

    N_in = len(lat)
    boundary_r   = np.zeros((N_in, 2))
    boundary_phi = np.zeros((N_in, 2))

    is_enclosed = is_point_enclosed(np.column_stack([long, lat]), points)

    lat_r  = lat  * np.pi / 180
    long_r = long * np.pi / 180
    pts_r  = points * np.pi / 180  # (M, 2) lon_r, lat_r

    pts_lat_r = pts_r[:, 1]
    pts_lon_r = pts_r[:, 0]

    for ii in range(N_in):
        d_lat  = pts_lat_r - lat_r[ii]
        d_long = pts_lon_r - long_r[ii]

        a = (np.sin(d_lat / 2)**2
             + np.cos(lat_r[ii]) * np.cos(pts_lat_r) * np.sin(d_long / 2)**2)
        R = 2 * np.arctan2(np.sqrt(a), np.sqrt(1 - a)) * 180 / np.pi

        phi = (180 / np.pi) * np.angle(
            1j * np.sin(d_long) * np.cos(pts_lat_r)
            + np.cos(lat_r[ii]) * np.sin(pts_lat_r)
            - np.sin(lat_r[ii]) * np.cos(pts_lat_r) * np.cos(d_long)
        )

        if is_enclosed[ii]:
            boundary_r[ii]   = [0, R.max()]
            boundary_phi[ii] = [0, 2 * np.pi]
        else:
            boundary_r[ii]   = [R.min(),   R.max()]
            boundary_phi[ii] = [phi.min(), phi.max()]

    return boundary_r, boundary_phi
