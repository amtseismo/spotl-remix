"""
earth_tide.py - Solid Earth tide computation.

Python equivalent of computeEarthTide.m (from etharm.f / ertid.f / cteput.f).

Computes the solid Earth tidal response (gravity, potential height,
displacement, tilt, strain) at a set of stations for a set of Doodson
tidal harmonics.
"""

import numpy as np
import copy
from .structures import TideEntry
from .phase import tide_phase_rotation


# ---------------------------------------------------------------------------
# Hard-coded Love numbers  (n=1,2,3,4 at indices 0,1,2,3)
# ---------------------------------------------------------------------------
_H_LOVE  = np.array([0.6114, 0.2891, 0.175,  0.0])
_SK_LOVE = np.array([0.3040, 0.09421, 0.043, 0.0])
_SL_LOVE = np.array([0.0832, 0.0145,  0.0103, 0.0])


def compute_earth_tide(load_struct, add=False):
    """
    Compute solid Earth tides for the stations and harmonics in load_struct.

    Parameters
    ----------
    load_struct : list of TideEntry  (output of nloadf, type='LoadTide')
    add         : bool
        If True, sum the Earth tide onto the load tide and return as
        'CombinedTide' (equivalent to calling with the 'a' flag in MATLAB).

    Returns
    -------
    list of TideEntry with Type='EarthTide'
    (or CombinedTide list if add=True)
    """
    if add:
        from .combine import combine_tide_struct
        load_entries = [te for te in load_struct if te.Type == 'LoadTide']
        earth_entries = compute_earth_tide(load_entries, add=False)
        return combine_tide_struct(*(load_entries + earth_entries), flag='c')

    station = load_struct[0].Station

    # Unique Doodson sets (preserve order of first occurrence)
    seen = {}
    for te in load_struct:
        key = tuple(te.DoodsonNum)
        if key not in seen:
            seen[key] = te
    unique_entries = list(seen.values())

    doodson_set = np.array([te.DoodsonNum for te in unique_entries])  # (K, 6)
    K = len(doodson_set)

    N_stations = len(station.Lat)

    # --- Spherical geometry at station ---
    geocen_fr, local_g, ctheta, stheta = _sph(station)

    # --- Amplitude, degree, order for each Doodson component ---
    harm_amp, n_degree, m_order = _cteput(doodson_set)
    harm_amp = np.abs(harm_amp)

    gM = 9.7982886
    aE = 6378140.0

    # Normalisation factors
    r_norm = np.sqrt(
        (2 * n_degree + 1) * _factorial_ratio(n_degree, m_order) / (4 * np.pi)
    )
    even_mask = (m_order % 2 == 0)
    r_norm[even_mask] *= -1

    # Flatten station x doodson pairs
    N_all = N_stations * K
    idx_st = np.repeat(np.arange(N_stations), K)   # shape (N_all,)
    idx_do = np.tile(np.arange(K), N_stations)      # shape (N_all,)

    gfr_a  = geocen_fr[idx_st]
    lg_a   = local_g[idx_st]
    ct_a   = ctheta[idx_st]
    st_a   = stheta[idx_st]

    n_a    = n_degree[idx_do]
    m_a    = m_order[idx_do]
    hamp_a = harm_amp[idx_do]
    rn_a   = r_norm[idx_do]
    nm1_a  = n_a - 1  # used as Love-number index (1-based -> 0-based)

    pN   = _internal_legendre(n_a, m_a, ct_a)
    pNm1 = _internal_legendre(n_a - 1, m_a, ct_a)
    pNm2 = _internal_legendre(n_a - 2, m_a, ct_a)

    # --- Potential height ---
    potr = hamp_a * (gM / lg_a) * gfr_a**n_a * rn_a * pN
    h_love  = _H_LOVE[nm1_a - 1]
    sk_love = _SK_LOVE[nm1_a - 1]
    sl_love = _SL_LOVE[nm1_a - 1]

    pot  = 1000 * potr * (1 + sk_love - h_love)

    # --- Gravity ---
    grav = hamp_a * (gM / aE) * n_a * gfr_a**(nm1_a) * rn_a * pN
    grav = 1e8 * grav * (1 + (2.0 / n_a) * h_love
                         - ((n_a + 1.0) / n_a) * sk_love)  # microgal

    # --- Strain ---
    sfac = (gM / (lg_a * aE * st_a**2)) * gfr_a**(nm1_a) * rn_a

    strain = np.zeros((N_all, 3))
    strain[:, 0] = 1e9 * hamp_a * sfac * (
        (h_love * st_a**2 + sl_love * (n_a * ct_a)**2 - n_a * sl_love) * pN
        - 2 * sl_love * (nm1_a) * (n_a + m_a) * ct_a * pNm1
        + sl_love * (n_a + m_a) * (nm1_a + m_a) * pNm2
    )
    strain[:, 1] = 1e9 * hamp_a * sfac * (
        (h_love * st_a**2 + sl_love * (n_a * ct_a**2 - m_a**2)) * pN
        - sl_love * (n_a + m_a) * ct_a * pNm1
    )
    strain[:, 2] = 1e9 * hamp_a * sfac * m_a * sl_love * (
        nm1_a * ct_a * pN - (n_a + m_a) * pNm1
    )

    # --- Tilt ---
    tilt = np.zeros((N_all, 2))
    tilt[:, 0] = -1e9 * (1 + sk_love - h_love) * hamp_a * st_a * sfac * (
        n_a * ct_a * pN - (n_a + m_a) * pNm1
    )
    tilt[:, 1] = 1e9 * (1 + sk_love - h_love) * hamp_a * st_a * sfac * m_a * pN

    # --- Displacement ---
    a_local = gfr_a * aE
    disp = np.zeros((N_all, 3))
    disp[:, 0] = 1e3 * h_love * potr
    disp[:, 1] = (a_local * sl_love / (1 + sk_love - h_love)) * (tilt[:, 0] / 1e6)
    disp[:, 2] = (a_local * sl_love / (1 + sk_love - h_love)) * (tilt[:, 1] / 1e6)

    # --- Re-orient following original SPOTL convention ---
    ips = np.sign(pot.real)
    grav_c  = ips * grav       + 0j
    pot_c   = ips * pot        + 0j
    disp_c  = disp[:, [1, 2, 0]] * np.column_stack([ips, 1j * ips, ips])
    tilt_c  = tilt[:, [1, 0]]    * np.column_stack([1j * ips, ips])
    strain_c = strain[:, [1, 0, 2]] * np.column_stack([ips, ips, -1j * ips])

    # --- Assemble output TideEntry list ---
    earth_tides = []
    for ii, te in enumerate(unique_entries):
        s_idx = slice(ii * N_stations, (ii + 1) * N_stations)
        entry = TideEntry(
            Station=station,
            Type='EarthTide',
            Phase='Local',
            Info=None,
            Darwin=te.Darwin,
            DoodsonNum=te.DoodsonNum,
            gravLoadTide=grav_c[s_idx],
            potentialHeight=pot_c[s_idx],
            displacement=disp_c[s_idx],
            tilt=tilt_c[s_idx],
            strain=strain_c[s_idx],
        )
        # Rotate to Greenwich if the original load was in Greenwich
        if te.Phase == 'Greenwich':
            entry = tide_phase_rotation(entry, 'g')
        earth_tides.append(entry)

    return earth_tides


# ---------------------------------------------------------------------------
# Helper: spherical geometry
# ---------------------------------------------------------------------------

def _sph(station):
    """
    Compute geocentric radius fraction, local g, cos(colatitude), sin(colatitude).
    From sph() in computeEarthTide.m / ertid.f.
    """
    gn = 9.798277692
    ae = 6378140.0
    f  = 0.00335281
    rm = 0.00344978

    lat = np.asarray(station.Lat, dtype=float)
    h   = np.asarray(station.Height, dtype=float)

    dvert  = (f * (1 + 0.5 * f) * np.sin(2 * lat * np.pi / 180)
              - 0.5 * f * f * np.sin(4 * lat * np.pi / 180))
    gcclat = np.pi / 2 - (lat * np.pi / 180 - dvert)

    ctheta = np.cos(gcclat)
    stheta = np.sin(gcclat)

    radn = 1 - f * ctheta**2 * (1 + 1.5 * f * stheta**2)

    g = gn * (1 + f - 1.5 * rm + f * (f - (27.0/14) * rm)
              + (2.5 * rm - f - f * (f - (39.0/14) * rm)) * ctheta**2
              - (f / 2.0) * (7 * f - 15 * rm) * (ctheta * stheta)**2)
    # Free-air correction
    g = g - g * (2 * h * (1 + f + rm - 2 * f * ctheta**2) / ae)

    return radn, g, ctheta, stheta


# ---------------------------------------------------------------------------
# Helper: Doodson-to-amplitude lookup (cteput)
# ---------------------------------------------------------------------------

# Hard-coded tidal amplitudes and Doodson numbers from computeEarthTide.m
_CTEPUT_AMP = np.array([
    .63192, .29400, .12099, .07966, .02383,-.02358, .02298, .01932,
    -.01786, .01720, .01601, .00467,-.00466,-.00451, .00447, .00447,
    .00259,-.00246,-.00218, .00197, .00195, .00192,-.00190, .00180,
    .36878,-.26221,-.12203,-.05020, .05001,-.04945, .02062, .02062,
    .01129,-.00954,-.00947,-.00802, .00741,-.00730, .00723,-.00714,
    -.00664, .00525, .00414, .00409, .00395, .00394, .00343, .00342,
    .00293, .00289, .00216, .00194,-.00194,-.00180,-.06663,-.03518,
    -.02762,-.01276,-.00673,-.00583,-.00529,-.00288,-.00258, .00765,
    .00210, .00100,-.00043
])

_CTEPUT_IDD = np.array([
    2, 0, 0, 0, 0, 0,  2, 2,-2, 0, 0, 0,  2,-1, 0, 1, 0, 0,  2, 2, 0,
    0, 0, 0,  2, 2, 0, 0, 1, 0,  2, 0, 0, 0,-1, 0,  2,-1, 2,-1, 0, 0,
    2,-2, 2, 0, 0, 0,  2, 1, 0,-1, 0, 0,  2, 2,-3, 0, 0, 1,  2,-2, 0,
    2, 0, 0,  2,-3, 2, 1, 0, 0,  2, 1,-2, 1, 0, 0,  2,-1, 0, 1,-1, 0,
    2, 3, 0,-1, 0, 0,  2, 1, 0, 1, 0, 0,  2, 2, 0, 0, 2, 0,  2, 2,-1,
    0, 0,-1,  2, 0,-1, 0, 0, 1,  2, 1, 0, 1, 1, 0,  2, 3, 0,-1, 1, 0,
    2, 0, 1, 0, 0,-1,  2, 0,-2, 2, 0, 0,  2,-3, 0, 3, 0, 0,  1, 1, 0,
    0, 0, 0,  1,-1, 0, 0, 0, 0,  1, 1,-2, 0, 0, 0,  1,-2, 0, 1, 0, 0,
    1, 1, 0, 0, 1, 0,  1,-1, 0, 0,-1, 0,  1, 2, 0,-1, 0, 0,  1, 0, 0,
    1, 0, 0,  1, 3, 0, 0, 0, 0,  1,-2, 2,-1, 0, 0,  1,-2, 0, 1,-1, 0,
    1,-3, 2, 0, 0, 0,  1, 0, 0,-1, 0, 0,  1, 1, 0, 0,-1, 0,  1, 3, 0,
    0, 1, 0,  1, 1,-3, 0, 0, 1,  1,-3, 0, 2, 0, 0,  1, 1, 2, 0, 0, 0,
    1, 0, 0, 1, 1, 0,  1, 2, 0,-1, 1, 0,  1, 2,-2, 1, 0, 0,  1, 0, 2,
    -1, 0, 0,  1,-1, 2, 0, 0, 0,  1, 3,-2, 0, 0, 0,  1, 1, 1, 0, 0,-1,
    1, 1,-1, 0, 0, 1,  1, 4, 0,-1, 0, 0,  1, 0,-2, 1, 0, 0,  1,-4, 2,
    1, 0, 0,  1,-2, 2,-1,-1, 0,  0, 2, 0, 0, 0, 0,  0, 1, 0,-1, 0, 0,
    0, 2, 0, 0, 1, 0,  0, 3, 0,-1, 0, 0,  0, 1,-2, 1, 0, 0,  0, 2,-2,
    0, 0, 0,  0, 3, 0,-1, 1, 0,  0, 2, 0,-2, 0, 0,  0, 2, 0, 0, 2, 0,
    3,0,0,0,0,0,  3,-1,0,1,0,0,  3,2,0,0,0,0,  3,0,0,0,-1,0
]).reshape(-1, 6)


def _cteput(doodson_set):
    """
    Return tidal amplitude, degree n, and order m for each Doodson set.
    Missing sets return NaN.
    """
    K = len(doodson_set)
    amp = np.full(K, np.nan)
    m_order  = np.zeros(K, dtype=int)
    n_degree = np.zeros(K, dtype=int)

    for ii, ds in enumerate(doodson_set):
        match = np.where(((_CTEPUT_IDD == ds).all(axis=1)))[0]
        if len(match):
            amp[ii] = _CTEPUT_AMP[match[0]]
        else:
            pass  # remains NaN
        m_order[ii]  = ds[0]

    n_degree[:] = 2
    n_degree[m_order == 3] = 3
    n_degree[m_order == 4] = 4

    return amp, n_degree, m_order


# ---------------------------------------------------------------------------
# Helper: internal Legendre polynomials (un-normalised, up to degree 4)
# ---------------------------------------------------------------------------

def _internal_legendre(n, m, c):
    """
    Evaluate associated Legendre polynomials P_n^m(c) for linear
    (not necessarily sorted) arrays of n, m, c.
    Only degrees 0-4 are supported.
    """
    n = np.asarray(n, dtype=int)
    m = np.asarray(m, dtype=int)
    c = np.asarray(c, dtype=float)
    s = np.sqrt(np.maximum(1 - c**2, 0.0))

    p = np.zeros_like(c)

    sel = (n == 0) & (m == 0)
    p[sel] = 1.0

    sel = (n == 1) & (m == 0); p[sel] = c[sel]
    sel = (n == 1) & (m == 1); p[sel] = s[sel]

    sel = (n == 2) & (m == 0); p[sel] = 0.5 * (3 * c[sel]**2 - 1)
    sel = (n == 2) & (m == 1); p[sel] = 3 * s[sel] * c[sel]
    sel = (n == 2) & (m == 2); p[sel] = 3 * s[sel]**2

    sel = (n == 3) & (m == 0); p[sel] = 0.5 * c[sel] * (5 * c[sel]**2 - 3)
    sel = (n == 3) & (m == 1); p[sel] = 1.5 * s[sel] * (5 * c[sel]**2 - 1)
    sel = (n == 3) & (m == 2); p[sel] = 15 * s[sel]**2 * c[sel]
    sel = (n == 3) & (m == 3); p[sel] = 15 * s[sel]**3

    sel = (n == 4) & (m == 0)
    p[sel] = (1/8) * (35 * c[sel]**4 - 30 * c[sel]**2 + 3)
    sel = (n == 4) & (m == 1)
    p[sel] = -2.5 * (7 * c[sel]**3 - 3) * s[sel]
    sel = (n == 4) & (m == 2)
    p[sel] = 7.5 * (7 * c[sel]**2 - 1) * s[sel]**2
    sel = (n == 4) & (m == 3)
    p[sel] = -105 * c[sel] * s[sel]**3
    sel = (n == 4) & (m == 4)
    p[sel] = 105 * s[sel]**4

    return p


def _factorial_ratio(n, m):
    """Compute (n-m)! / (n+m)! element-wise for integer arrays."""
    from scipy.special import factorial as _fac
    n = np.asarray(n, dtype=float)
    m = np.asarray(m, dtype=float)
    return _fac(n - m) / _fac(n + m)
