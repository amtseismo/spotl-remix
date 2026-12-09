"""
spotl - Python port of Duncan Agnew's FORTRAN SPOTL tidal loading package.

Originally translated from MATLAB by Charlie Sievers @ UNAVCO (2012).
Python port preserves the full computational functionality.

Main entry points:
    nloadf          - Compute ocean tidal loading
    compute_earth_tide - Compute solid Earth tides
    hartid          - Build time series from tidal harmonics
    harprp          - Compute derived tidal fields (strain, tilt, displacement)
    combine_tide_struct - Combine load and Earth tide structures
    make_station    - Create a station structure
    tide_phase_rotation - Rotate tidal phase (local <-> Greenwich)
    phasor          - Convert complex amplitudes to magnitude/phase
    oclook          - Direct ocean-tide lookup at a station
"""

from .station import make_station
from .phase import tide_phase_rotation, phasor
from .combine import combine_tide_struct
from .earth_tide import compute_earth_tide
from .nloadf import nloadf
from .hartid import hartid
from .harprp import harprp
from .read_files import read_tide_model_file, read_greens_function_file, read_polygon_file
from .tide_model_lookup import tide_model_lookup
from .lndsea import lndsea
from .utils import julian_date, leap_year, is_point_enclosed, r_theta_boundary
from .oclook import oclook

__all__ = [
    'make_station',
    'tide_phase_rotation', 'phasor',
    'combine_tide_struct',
    'compute_earth_tide',
    'nloadf',
    'hartid',
    'harprp',
    'read_tide_model_file', 'read_greens_function_file', 'read_polygon_file',
    'tide_model_lookup',
    'lndsea',
    'julian_date', 'leap_year', 'is_point_enclosed', 'r_theta_boundary',
    'oclook',
]
