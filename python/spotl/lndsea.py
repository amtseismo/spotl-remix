"""
lndsea.py - Land/sea lookup using SPOTL binary data files.

Python equivalent of lndsea.m (direct translation of Duncan Agnew's FORTRAN).

Requires the SPOTL data files:
    lndsea.ind      -- 1/2-degree index grid  (int16, little-endian)
    lndsea_mat.bit  -- fine-resolution bitmap (uint32, little-endian)

These files are distributed with the SPOTL package
(https://igppweb.ucsd.edu/~agnew/Spotl/spotlmain.html).
Set the SPOTL_DATA_DIR environment variable, or place the files in the
working directory.

File format notes (from the actual SPOTL distribution):
  lndsea.ind  : little-endian int16, with 2-int16 Fortran record markers
                at the start and end (skip them). The 720×360 grid covers
                the globe in 1/2° cells. Values: -1=land, -2=ocean,
                positive = 1-based block index into lndsea_mat.bit for
                mixed cells.
  lndsea_mat.bit : little-endian uint32 bitmap, 32 words per mixed cell,
                each word covers 32 fine sub-cells in longitude; individual
                bits cover sub-cells in latitude. bit=1 → land, bit=0 → sea.
"""

import os
import numpy as np

# Location for SPOTL data files; can be overridden at runtime
_DATA_DIR = os.environ.get('SPOTL_DATA_DIR', '.')

# Module-level cache (mimics MATLAB's persistent)
_lndsea_cache = None


def _load_lndsea_data():
    global _lndsea_cache
    if _lndsea_cache is not None:
        return _lndsea_cache

    ind_file = os.path.join(_DATA_DIR, 'lndsea.ind')
    bit_file = os.path.join(_DATA_DIR, 'lndsea_mat.bit')

    if not os.path.isfile(ind_file):
        raise FileNotFoundError(
            f"SPOTL land/sea index file not found: {ind_file!r}\n"
            "Set SPOTL_DATA_DIR to the directory containing "
            "lndsea.ind and lndsea_mat.bit")

    # int16 little-endian, skip first 2 and last 2 shorts (Fortran record markers)
    index_data_raw = np.fromfile(ind_file, dtype='<i2')
    index_data = index_data_raw[2:-2].astype(np.int16)

    bit_data = np.fromfile(bit_file, dtype='<u4').astype(np.uint32)

    _lndsea_cache = (index_data, bit_data)
    return _lndsea_cache


def lndsea(input_lat, input_lon):
    """
    Determine if geographic points are land (1) or water (2).

    Parameters
    ----------
    input_lat : array-like  Geodetic latitude  [degrees]
    input_lon : array-like  Longitude           [degrees, any range]

    Returns
    -------
    is_land : ndarray of int8  1 = land, 2 = water  (same shape as input)
    """
    input_lat = np.asarray(input_lat, dtype=float)
    input_lon = np.asarray(input_lon, dtype=float)
    if input_lat.shape != input_lon.shape:
        raise ValueError("input_lat and input_lon must have the same shape")

    orig_shape = input_lat.shape
    lat = input_lat.ravel()
    lon = input_lon.ravel()
    N   = len(lat)

    is_land = np.full(N, -1, dtype=np.int8)
    index_data, bit_data = _load_lndsea_data()

    remaining = np.arange(N)

    # Arctic: treat as ocean
    mask = lat[remaining] >= 85
    is_land[remaining[mask]] = 2
    remaining = remaining[~mask]
    if len(remaining) == 0:
        return is_land.reshape(orig_shape)

    # Antarctic: treat as land
    mask = lat[remaining] <= -87
    is_land[remaining[mask]] = 1
    remaining = remaining[~mask]
    if len(remaining) == 0:
        return is_land.reshape(orig_shape)

    lat_from_np = 90 - lat[remaining]
    lon_east    = lon[remaining] % 360

    idx_lat = np.floor(lat_from_np * 2).astype(int)
    idx_lon = np.floor(lon_east    * 2).astype(int)

    # 1-based index into lndsea.ind  (720 columns, 360 rows)
    idx_ind = 720 * idx_lat + idx_lon  # 0-based

    ind_vals = index_data[idx_ind]

    # Negative values mean uniform land (1) or ocean (2)
    uniform_mask = ind_vals < 0
    is_land[remaining[uniform_mask]] = (-ind_vals[uniform_mask]).astype(np.int8)
    remaining = remaining[~uniform_mask]
    ind_vals  = ind_vals[~uniform_mask]
    lon_east  = lon_east[~uniform_mask]
    if len(remaining) == 0:
        return is_land.reshape(orig_shape)

    # For mixed cells, use the fine 32x32 bitmap
    # bitArrayLat: which bit  (1-32)
    # bitArrayLon: which uint32 in the block of 32
    lat_rem = lat[remaining]
    bit_lat = np.minimum(
        np.floor(32 * (2 * lat_rem - np.ceil(2 * lat_rem) + 1)).astype(int) + 1,
        32)
    bit_lon = np.minimum(
        1 + np.floor(32 * (2 * lon_east - np.floor(2 * lon_east))).astype(int),
        32)

    # ind_vals are 1-based block indices into the bit file
    idx_bit = 32 * (ind_vals.astype(int) - 1) + bit_lon - 1  # 0-based

    # Extract individual bits
    for ii in range(1, 33):
        sel = bit_lat == ii
        if sel.any():
            bits = np.bitwise_and(
                np.right_shift(bit_data[idx_bit[sel]], np.uint32(ii - 1)),
                np.uint32(1)).astype(np.int8)
            is_land[remaining[sel]] = 2 - bits  # bit=1 -> land(1), bit=0 -> ocean(2)

    return is_land.reshape(orig_shape)
