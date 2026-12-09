"""
harprp.py - Compute derived tidal fields from a TideEntry list.

Python equivalent of harprp.m (Charlie Sievers, UNAVCO, 2012).

Supported derived fields
------------------------
Strain:
    VolumeStrain          (no azimuth needed)
    ArealStrain
    DifferentialStrain
    EngineeringStrain
    StrainN, StrainE, StrainNE
    ExtentionStrain(Az)   (requires azimuth)
    ShearStrain(Az)

Displacement:
    VerticalDisp          (no azimuth)
    DispN, DispE
    HorizontalDisp(Az)    (requires azimuth)

Tilt:
    TiltN, TiltE          (no azimuth)
    Tilt(Az)              (requires azimuth)
"""

import numpy as np
import copy
from typing import Union, List, Optional

from .structures import TideEntry


_FIELDS_WITH_AZ    = {'ExtentionStrain', 'ShearStrain', 'HorizontalDisp', 'Tilt'}
_FIELDS_WITHOUT_AZ = {
    'VolumeStrain', 'ArealStrain', 'DifferentialStrain', 'EngineeringStrain',
    'VerticalDisp', 'TiltE', 'TiltN', 'StrainE', 'StrainN', 'StrainNE',
    'DispN', 'DispE',
}
_FIELDS_STRAIN = {
    'ExtentionStrain', 'ShearStrain', 'VolumeStrain', 'ArealStrain',
    'DifferentialStrain', 'EngineeringStrain', 'StrainN', 'StrainE', 'StrainNE',
}
_FIELDS_TILT   = {'TiltN', 'TiltE', 'Tilt'}
_FIELDS_DISP   = {'HorizontalDisp', 'VerticalDisp', 'DispN', 'DispE'}


def harprp(tide_struct, field, azimuth=None):
    """
    Add a derived field to each TideEntry in tide_struct.

    Parameters
    ----------
    tide_struct : list of TideEntry  (modified in place; a deep copy is returned)
    field       : str or list of str  Derived field name(s) to compute.
    azimuth     : float or None  Azimuth in degrees (0=North, clockwise).
                  Required for ExtentionStrain, ShearStrain, HorizontalDisp, Tilt.

    Returns
    -------
    (tide_struct, field_name) where field_name is the actual attribute name set
    on each TideEntry.  When a list of fields is given, returns
    (tide_struct, [name1, name2, ...]).
    """
    if isinstance(field, list):
        field_names = []
        for f in field:
            tide_struct, fn = harprp(tide_struct, f, azimuth)
            field_names.append(fn)
        return tide_struct, field_names

    tide_struct = copy.deepcopy(tide_struct)

    # Check if already computed
    if hasattr(tide_struct[0], field) and getattr(tide_struct[0], field) is not None:
        return tide_struct, field

    field_canon = _canonical_name(field)
    if field_canon is None:
        raise ValueError(
            f"Field {field!r} is not a recognised derived tidal field. "
            f"Valid fields: {sorted(_FIELDS_WITH_AZ | _FIELDS_WITHOUT_AZ)}")

    needs_az = field_canon in _FIELDS_WITH_AZ
    if needs_az and azimuth is None:
        raise ValueError(f"Field {field_canon!r} requires an azimuth argument.")

    # Build output field name
    if needs_az:
        az_deg = float(azimuth) % 360
        field_out = f"{field_canon}{round(az_deg):d}"
    else:
        field_out = field_canon

    # Pre-compute rotation matrices for azimuthal fields
    if needs_az:
        az_rad = -az_deg * np.pi / 180
        caz    = np.cos(az_rad)
        saz    = np.sin(az_rad)
        rot3   = np.array([
            [caz**2,     saz**2,       -caz * saz],
            [saz**2,     caz**2,        caz * saz],
            [2*saz*caz, -2*caz*saz,  (caz**2 - saz**2)],
        ])
        rot2   = np.array([[caz, -saz], [saz, caz]])

    # Conversion vectors
    switch = field_canon
    if   switch == 'VolumeStrain':       matrix = np.array([2/3, 2/3, 0.0])
    elif switch == 'ArealStrain':        matrix = np.array([1.0, 1.0, 0.0])
    elif switch == 'DifferentialStrain': matrix = np.array([1.0,-1.0, 0.0])
    elif switch == 'EngineeringStrain':  matrix = np.array([0.0, 0.0, 2.0])
    elif switch == 'ExtentionStrain':    matrix = rot3 @ np.array([0.0, 1.0, 0.0])
    elif switch == 'ShearStrain':        matrix = rot3 @ np.array([0.0, 0.0, 1.0])
    elif switch == 'StrainN':            matrix = np.array([0.0, 1.0, 0.0])
    elif switch == 'StrainE':            matrix = np.array([1.0, 0.0, 0.0])
    elif switch == 'StrainNE':           matrix = np.array([0.0, 0.0, 1.0])
    elif switch == 'Tilt':               matrix = rot2 @ np.array([0.0, 1.0])
    elif switch == 'TiltE':              matrix = np.array([1.0, 0.0])
    elif switch == 'TiltN':              matrix = np.array([0.0, 1.0])
    elif switch == 'HorizontalDisp':
        matrix = np.concatenate([rot2 @ np.array([0.0, 1.0]), [0.0]])
    elif switch == 'VerticalDisp':       matrix = np.array([0.0, 0.0, 1.0])
    elif switch == 'DispN':              matrix = np.array([1.0, 0.0, 0.0])
    elif switch == 'DispE':              matrix = np.array([0.0, 1.0, 0.0])
    else:
        raise ValueError(f"Unknown field: {field_canon!r}")

    for te in tide_struct:
        if field_canon in _FIELDS_STRAIN:
            data = te.strain          # (N, 3) complex
        elif field_canon in _FIELDS_TILT:
            data = te.tilt            # (N, 2) complex
        elif field_canon in _FIELDS_DISP:
            data = te.displacement    # (N, 3) complex
        else:
            raise ValueError(f"Cannot apply field {field_canon!r}")

        if data is None:
            raise AttributeError(
                f"TideEntry has no data for {field_canon!r} "
                f"(source array is None)")

        result = data @ matrix        # (N,) complex
        # Dynamically add the attribute
        object.__setattr__(te, field_out, result)

    return tide_struct, field_out


def _canonical_name(field):
    """Return the canonical capitalisation for a field name, or None."""
    all_fields = _FIELDS_WITH_AZ | _FIELDS_WITHOUT_AZ
    for f in all_fields:
        if f.lower() == field.lower():
            return f
    return None
