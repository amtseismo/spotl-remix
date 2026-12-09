"""
structures.py - Core tidal data structures.

The TideEntry dataclass mirrors the MATLAB structure produced by nloadf,
computeEarthTide, and related functions.
"""

import numpy as np
from dataclasses import dataclass, field
from typing import Optional, Any


@dataclass
class TideEntry:
    """
    One tidal constituent (Doodson component) for a set of stations.

    Fields
    ------
    Station         : Station object
    Type            : str   'LoadTide', 'EarthTide', 'CombinedTide', 'OceanTide'
    Phase           : str   'Local' or 'Greenwich'
    Info            : dict  Metadata about how the entry was computed
    Darwin          : str   Darwin symbol (e.g. 'M2', 'O1')
    DoodsonNum      : ndarray (6,)  Doodson numbers
    gravLoadTide    : ndarray (N,)  complex  gravity  [micro-gal]
    potentialHeight : ndarray (N,)  complex  potential height [mm]
    displacement    : ndarray (N,3) complex  E,N,Up displacement [mm]
    tilt            : ndarray (N,2) complex  E,N tilt [nano-radian]
    strain          : ndarray (N,3) complex  Ee, En, Ene engineering strain [nano-strain]
    """
    Station:         Any
    Type:            str
    Phase:           str
    Info:            Any
    Darwin:          str
    DoodsonNum:      np.ndarray
    gravLoadTide:    Optional[np.ndarray] = None
    potentialHeight: Optional[np.ndarray] = None
    displacement:    Optional[np.ndarray] = None
    tilt:            Optional[np.ndarray] = None
    strain:          Optional[np.ndarray] = None

    def copy(self):
        import copy
        return copy.deepcopy(self)
