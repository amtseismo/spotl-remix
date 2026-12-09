"""
combine.py - Combine tidal constituent structures.

Python equivalent of combineTideStruct.m
"""

import numpy as np
import copy
from .structures import TideEntry
from .phase import tide_phase_rotation


_DATA_FIELDS = {'gravLoadTide', 'potentialHeight', 'displacement',
                'tilt', 'strain'}
_OBLIGATORY  = {'Station', 'Type', 'Phase', 'Darwin', 'DoodsonNum'}


def combine_tide_struct(*args, flag='s'):
    """
    Combine multiple tidal constituent lists into one, summing by Darwin symbol.

    Parameters
    ----------
    *args : one or more lists of TideEntry objects (or single TideEntry)
    flag  : 's' (separate, default) or 'c' (combine load+earth into CombinedTide)

    Returns
    -------
    list of TideEntry
    """
    # Normalize all args to lists of TideEntry
    flat = []
    for a in args:
        if isinstance(a, TideEntry):
            flat.append(a)
        else:
            flat.extend(a)

    if not flat:
        raise ValueError("combine_tide_struct: no input structures")

    # Remove empty entries (Station is None)
    flat = [te for te in flat if te.Station is not None]

    # Only handle Earth, Load, Combined
    good_types = {'EarthTide', 'LoadTide', 'CombinedTide'}
    for te in flat:
        if te.Type not in good_types:
            raise ValueError(
                f"combine_tide_struct only supports EarthTide/LoadTide/"
                f"CombinedTide; got {te.Type!r}")

    # Recurse if mixed types (partition by type)
    types = [te.Type for te in flat]
    load_list     = [te for te in flat if te.Type == 'LoadTide']
    earth_list    = [te for te in flat if te.Type == 'EarthTide']
    combined_list = [te for te in flat if te.Type == 'CombinedTide']

    n_types_present = sum([bool(load_list), bool(earth_list), bool(combined_list)])

    if n_types_present > 1:
        load_out     = combine_tide_struct(*load_list)     if load_list    else []
        earth_out    = combine_tide_struct(*earth_list)    if earth_list   else []
        combined_out = combine_tide_struct(*combined_list) if combined_list else []

        if flag == 's' or not load_list or not earth_list:
            return load_out + earth_out + combined_out
        else:  # flag == 'c': merge matching constituents
            d_load  = np.array([te.DoodsonNum for te in load_out])
            d_earth = np.array([te.DoodsonNum for te in earth_out])
            # Find matches
            pass_load  = []
            pass_earth = []
            for i, dl in enumerate(d_load):
                for j, de in enumerate(d_earth):
                    if np.array_equal(dl, de):
                        pass_load.append(i)
                        pass_earth.append(j)
                        break
            # Mark matched ones as CombinedTide and re-combine
            for i in pass_load:
                load_out[i] = copy.deepcopy(load_out[i])
                load_out[i].Type = 'CombinedTide'
            for j in pass_earth:
                earth_out[j] = copy.deepcopy(earth_out[j])
                earth_out[j].Type = 'CombinedTide'
            return combine_tide_struct(*(load_out + earth_out))

    # --- All same type: combine by Darwin symbol ---
    # Station consistency check
    station0 = flat[0].Station
    for te in flat[1:]:
        for field in ('Lat', 'Long', 'Height'):
            a = getattr(station0, field)
            b = getattr(te.Station, field)
            if not np.allclose(a, b):
                raise ValueError(
                    f"Attempting to combine entries from different stations")

    # Group by Darwin symbol (case-insensitive)
    darwin_symbols = [te.Darwin.lower() for te in flat]
    unique_symbols = []
    seen = set()
    for s in darwin_symbols:
        if s not in seen:
            unique_symbols.append(s)
            seen.add(s)

    output = []
    for sym in unique_symbols:
        indices = [i for i, s in enumerate(darwin_symbols) if s == sym]
        base = copy.deepcopy(flat[indices[0]])
        for i in indices[1:]:
            other = flat[i]
            # Rotate phase to match base if needed
            if other.Phase != base.Phase:
                other = tide_phase_rotation([other], base.Phase)[0]
            # Sum numeric data fields
            for fname in _DATA_FIELDS:
                bv = getattr(base,  fname)
                ov = getattr(other, fname)
                if bv is not None and ov is not None:
                    setattr(base, fname, bv + ov)
            # Concatenate Info
            if base.Info is not None and other.Info is not None:
                if isinstance(base.Info, list):
                    base.Info = base.Info + ([other.Info] if not isinstance(other.Info, list) else other.Info)
                else:
                    base.Info = [base.Info, other.Info]
        output.append(base)

    return output
