"""
oclook.py - Direct ocean-tide lookup at a station.

Python equivalent of oclook.m
"""

import numpy as np
from .structures import TideEntry
from .read_files import read_tide_model_file
from .tide_model_lookup import tide_model_lookup


def oclook(station, tide_model):
    """
    Look up ocean tide amplitude at a station (fine grid, ignore land/sea mask).

    Parameters
    ----------
    station    : Station
    tide_model : str, dict, or list  Tide model file(s) or loaded model(s).

    Returns
    -------
    list of TideEntry with Type='OceanTide'
    """
    if not isinstance(tide_model, (list, dict)) or isinstance(tide_model, str):
        tide_models = read_tide_model_file(tide_model)
    else:
        tide_models = read_tide_model_file(tide_model)

    lat  = station.Lat.ravel()
    long = station.Long.ravel()

    output = []
    for tm in tide_models:
        amp = np.conj(tide_model_lookup(tm, lat, long, fingrd='f', use_lndsea=False))
        entry = TideEntry(
            Station=station,
            Type='OceanTide',
            Phase='Greenwich',
            Info={'TideModel': tm['file']},
            Darwin=tm['Darwin'],
            DoodsonNum=tm['DoodsonNum'],
            gravLoadTide=None,
            potentialHeight=None,
            displacement=None,
            tilt=None,
            strain=None,
        )
        # Store the ocean tide in a custom attribute
        object.__setattr__(entry, 'oceanTide', amp)
        output.append(entry)

    return output
