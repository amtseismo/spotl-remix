"""
phase.py - Tidal phase rotation and phasor conversion.

Python equivalents of:
    tidePhaseRotation.m
    phasor.m
"""

import numpy as np
import copy
from typing import Union, List


# Fields that are not rotated
_IGNORE_FIELDS = {'Station', 'Type', 'Phase', 'Info', 'Darwin', 'DoodsonNum'}


def _apply_rotation(tide_entry, rot):
    """
    Multiply every numeric data array in tide_entry by rot (broadcast over columns).
    rot is a (N,) complex array where N is the number of stations.
    """
    from .structures import TideEntry
    te = copy.deepcopy(tide_entry)
    data_fields = [f for f in vars(te) if f not in _IGNORE_FIELDS]
    for fname in data_fields:
        value = getattr(te, fname)
        if value is None or not isinstance(value, np.ndarray):
            continue
        if not np.iscomplexobj(value):
            continue
        # value shape: (N,) or (N, C)
        if value.ndim == 1:
            setattr(te, fname, value * rot)
        else:
            # Broadcast rot as a column
            setattr(te, fname, value * rot[:, np.newaxis])
    return te


def tide_phase_rotation(tide_struct, phase):
    """
    Rotate the phase of all components in a list of TideEntry objects.

    Parameters
    ----------
    tide_struct : TideEntry or list of TideEntry
    phase       : str or float or array-like
        'l' / 'local'      -> convert to Local phase
        'g' / 'greenwich'  -> convert to Greenwich phase
        number(s)          -> add a constant phase rotation in degrees

    Returns
    -------
    list of TideEntry (or single TideEntry if one was passed)
    """
    from .structures import TideEntry

    single = isinstance(tide_struct, TideEntry)
    if single:
        tide_list = [tide_struct]
    else:
        tide_list = list(tide_struct)

    result = []

    if isinstance(phase, str):
        long = tide_list[0].Station.Long
        if phase.lower().startswith('l'):
            # Greenwich -> Local
            for te in tide_list:
                if te.Phase == 'Greenwich':
                    angle = -long
                    rot = np.exp(1j * te.DoodsonNum[0] * angle * np.pi / 180)
                    te = _apply_rotation(te, rot)
                    te.Phase = 'Local'
                result.append(te)
        elif phase.lower().startswith('g'):
            # Local -> Greenwich
            for te in tide_list:
                if te.Phase == 'Local':
                    angle = long
                    rot = np.exp(1j * te.DoodsonNum[0] * angle * np.pi / 180)
                    te = _apply_rotation(te, rot)
                    te.Phase = 'Greenwich'
                result.append(te)
        else:
            raise ValueError(f"Unknown phase string: {phase!r}")
    else:
        # Constant phase rotation in degrees
        long = tide_list[0].Station.Long
        angle = np.atleast_1d(np.asarray(phase, dtype=float))
        if len(angle) == 1:
            angle = np.full_like(long, angle[0])
        elif len(angle) != len(long):
            raise ValueError("phase array length must match number of stations")
        rot = np.exp(1j * angle * np.pi / 180)
        for te in tide_list:
            result.append(_apply_rotation(te, rot))

    if single:
        return result[0]
    return result


# ---------------------------------------------------------------------------
# phasor
# ---------------------------------------------------------------------------

def phasor(x):
    """
    Convert complex amplitudes to [amplitude, phase_degrees] pairs.

    For an (N, M) complex array the output is (N, 2*M) where columns
    alternate amplitude and phase: [amp1, ph1, amp2, ph2, ...].

    Also handles TideEntry objects and lists thereof (recursively converts
    each complex array field in place and returns a copy).

    Parameters
    ----------
    x : complex ndarray, TideEntry, or list of TideEntry

    Returns
    -------
    Same type as input but with real-valued amplitude/phase representation.
    """
    from .structures import TideEntry

    if isinstance(x, TideEntry):
        te = copy.deepcopy(x)
        for fname in vars(te):
            val = getattr(te, fname)
            if isinstance(val, np.ndarray) and np.iscomplexobj(val):
                setattr(te, fname, phasor(val))
        return te

    if isinstance(x, list) and x and isinstance(x[0], TideEntry):
        return [phasor(te) for te in x]

    x = np.atleast_2d(np.asarray(x))
    N, M = x.shape
    out = np.zeros((N, 2 * M))
    for ii in range(M):
        out[:, 2 * ii]     = np.abs(x[:, ii])
        out[:, 2 * ii + 1] = np.angle(x[:, ii]) * 180.0 / np.pi
    return out.squeeze()
