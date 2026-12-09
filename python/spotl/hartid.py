"""
hartid.py - Reconstruct a tidal time series from harmonic constituents.

Python equivalent of hartid.m (from Duncan Agnew's FORTRAN SPOTL, via Charlie
Sievers' MATLAB port).

The function uses an admittance spline over the larger set of well-known tidal
frequencies to interpolate between the input harmonics and produce a denser
spectrum, then sums the cosines to build the time series.
"""

import numpy as np
import warnings
from scipy.interpolate import CubicSpline

from .structures import TideEntry
from .phase import tide_phase_rotation


# ---------------------------------------------------------------------------
# Large harmonic sets (from getHarmonicFreqAmp in hartid.m)
# These are the Doodson numbers and their equilibrium amplitudes.
# ---------------------------------------------------------------------------

_IDD = np.array([
    2,   0,   0,   0,   0,   0,       2,   2,  -2,   0,   0,   0,       2,  -1,   0,   1,   0,   0,
    2,   2,   0,   0,   0,   0,       2,   2,   0,   0,   1,   0,       2,   0,   0,   0,  -1,   0,
    2,  -1,   2,  -1,   0,   0,       2,  -2,   2,   0,   0,   0,       2,   1,   0,  -1,   0,   0,
    2,   2,  -3,   0,   0,   1,       2,  -2,   0,   2,   0,   0,       2,  -3,   2,   1,   0,   0,
    2,   1,  -2,   1,   0,   0,       2,  -1,   0,   1,  -1,   0,       2,   3,   0,  -1,   0,   0,
    2,   1,   0,   1,   0,   0,       2,   2,   0,   0,   2,   0,       2,   2,  -1,   0,   0,  -1,
    2,   0,  -1,   0,   0,   1,       2,   1,   0,   1,   1,   0,       2,   3,   0,  -1,   1,   0,
    2,   0,   1,   0,   0,  -1,       2,   0,  -2,   2,   0,   0,       2,  -3,   0,   3,   0,   0,
    2,  -2,   3,   0,   0,  -1,       2,   4,   0,   0,   0,   0,       2,  -1,   1,   1,   0,  -1,
    2,  -1,   3,  -1,   0,  -1,       2,   2,   0,   0,  -1,   0,       2,  -1,  -1,   1,   0,   1,
    2,   4,   0,   0,   1,   0,       2,  -3,   4,  -1,   0,   0,       2,  -1,   2,  -1,  -1,   0,
    2,   3,  -2,   1,   0,   0,       2,   1,   2,  -1,   0,   0,       2,  -4,   2,   2,   0,   0,
    2,   4,  -2,   0,   0,   0,       2,   0,   2,   0,   0,   0,       2,  -2,   2,   0,  -1,   0,
    2,   2,  -4,   0,   0,   2,       2,   2,  -2,   0,  -1,   0,       2,   1,   0,  -1,  -1,   0,
    2,  -1,   1,   0,   0,   0,       2,   2,  -1,   0,   0,   1,       2,   2,   1,   0,   0,  -1,
    2,  -2,   0,   2,  -1,   0,       2,  -2,   4,  -2,   0,   0,       2,   2,   2,   0,   0,   0,
    2,  -4,   4,   0,   0,   0,       2,  -1,   0,  -1,  -2,   0,       2,   1,   2,  -1,   1,   0,
    2,  -1,  -2,   3,   0,   0,       2,   3,  -2,   1,   1,   0,       2,   4,   0,  -2,   0,   0,
    2,   0,   0,   2,   0,   0,       2,   0,   2,  -2,   0,   0,       2,   0,   2,   0,   1,   0,
    2,  -3,   3,   1,   0,  -1,       2,   0,   0,   0,  -2,   0,       2,   4,   0,   0,   2,   0,
    2,   4,  -2,   0,   1,   0,       2,   0,   0,   0,   0,   2,       2,   1,   0,   1,   2,   0,
    2,   0,  -2,   0,  -2,   0,       2,  -2,   1,   0,   0,   1,       2,  -2,   1,   2,   0,  -1,
    2,  -1,   1,  -1,   0,   1,       2,   5,   0,  -1,   0,   0,       2,   1,  -3,   1,   0,   1,
    2,  -2,  -1,   2,   0,   1,       2,   3,   0,  -1,   2,   0,       2,   1,  -2,   1,  -1,   0,
    2,   5,   0,  -1,   1,   0,       2,  -4,   0,   4,   0,   0,       2,  -3,   2,   1,  -1,   0,
    2,  -2,   1,   1,   0,   0,       2,   4,   0,  -2,   1,   0,       2,   0,   0,   2,   1,   0,
    2,  -5,   4,   1,   0,   0,       2,   0,   2,   0,   2,   0,       2,  -1,   2,   1,   0,   0,
    2,   5,  -2,  -1,   0,   0,       2,   1,  -1,   0,   0,   0,       2,   2,  -2,   0,   0,   2,
    2,  -5,   2,   3,   0,   0,       2,  -1,  -2,   1,  -2,   0,       2,  -3,   5,  -1,   0,  -1,
    2,  -1,   0,   0,   0,   1,       2,  -2,   0,   0,  -2,   0,       2,   0,  -1,   1,   0,   0,
    2,  -3,   1,   1,   0,   1,       2,   3,   0,  -1,  -1,   0,       2,   1,   0,   1,  -1,   0,
    2,  -1,   2,   1,   1,   0,       2,   0,  -3,   2,   0,   1,       2,   1,  -1,  -1,   0,   1,
    2,  -3,   0,   3,  -1,   0,       2,   0,  -2,   2,  -1,   0,       2,  -4,   3,   2,   0,  -1,
    2,  -1,   0,   1,  -2,   0,       2,   5,   0,  -1,   2,   0,       2,  -4,   5,   0,   0,  -1,
    2,  -2,   4,   0,   0,  -2,       2,  -1,   0,   1,   0,   2,       2,  -2,  -2,   4,   0,   0,
    2,   3,  -2,  -1,  -1,   0,       2,  -2,   5,  -2,   0,  -1,       2,   0,  -1,   0,  -1,   1,
    2,   5,  -2,  -1,   1,   0,       1,   1,   0,   0,   0,   0,       1,  -1,   0,   0,   0,   0,
    1,   1,  -2,   0,   0,   0,       1,  -2,   0,   1,   0,   0,       1,   1,   0,   0,   1,   0,
    1,  -1,   0,   0,  -1,   0,       1,   2,   0,  -1,   0,   0,       1,   0,   0,   1,   0,   0,
    1,   3,   0,   0,   0,   0,       1,  -2,   2,  -1,   0,   0,       1,  -2,   0,   1,  -1,   0,
    1,  -3,   2,   0,   0,   0,       1,   0,   0,  -1,   0,   0,       1,   1,   0,   0,  -1,   0,
    1,   3,   0,   0,   1,   0,       1,   1,  -3,   0,   0,   1,       1,  -3,   0,   2,   0,   0,
    1,   1,   2,   0,   0,   0,       1,   0,   0,   1,   1,   0,       1,   2,   0,  -1,   1,   0,
    1,   0,   2,  -1,   0,   0,       1,   2,  -2,   1,   0,   0,       1,   3,  -2,   0,   0,   0,
    1,  -1,   2,   0,   0,   0,       1,   1,   1,   0,   0,  -1,       1,   1,  -1,   0,   0,   1,
    1,   4,   0,  -1,   0,   0,       1,  -4,   2,   1,   0,   0,       1,   0,  -2,   1,   0,   0,
    1,  -2,   2,  -1,  -1,   0,       1,   3,   0,  -2,   0,   0,       1,  -1,   0,   2,   0,   0,
    1,  -1,   0,   0,  -2,   0,       1,   3,   0,   0,   2,   0,       1,  -3,   2,   0,  -1,   0,
    1,   4,   0,  -1,   1,   0,       1,   0,   0,  -1,  -1,   0,       1,   1,  -2,   0,  -1,   0,
    1,  -3,   0,   2,  -1,   0,       1,   1,   0,   0,   2,   0,       1,   1,  -1,   0,   0,  -1,
    1,  -1,  -1,   0,   0,   1,       1,   0,   2,  -1,   1,   0,       1,  -1,   1,   0,   0,  -1,
    1,  -1,  -2,   2,   0,   0,       1,   2,  -2,   1,   1,   0,       1,  -4,   0,   3,   0,   0,
    1,  -1,   2,   0,   1,   0,       1,   3,  -2,   0,   1,   0,       1,   2,   0,  -1,  -1,   0,
    1,   0,   0,   1,  -1,   0,       1,  -2,   2,   1,   0,   0,       1,   4,  -2,  -1,   0,   0,
    1,  -3,   3,   0,   0,  -1,       1,  -2,   1,   1,   0,  -1,       1,  -2,   3,  -1,   0,  -1,
    1,   0,  -2,   1,  -1,   0,       1,  -2,  -1,   1,   0,   1,       1,   4,  -2,   1,   0,   0,
    1,  -4,   4,  -1,   0,   0,       1,  -4,   2,   1,  -1,   0,       1,   5,  -2,   0,   0,   0,
    1,   3,   0,  -2,   1,   0,       1,  -5,   2,   2,   0,   0,       1,   2,   0,   1,   0,   0,
    1,   1,   3,   0,   0,  -1,       1,  -2,   0,   1,  -2,   0,       1,   4,   0,  -1,   2,   0,
    1,   1,  -4,   0,   0,   2,       1,   5,   0,  -2,   0,   0,       1,  -1,   0,   2,   1,   0,
    1,  -2,   1,   0,   0,   0,       1,   4,  -2,   1,   1,   0,       1,  -3,   4,  -2,   0,   0,
    1,  -1,   3,   0,   0,  -1,       1,   3,  -3,   0,   0,   1,       1,   5,  -2,   0,   1,   0,
    1,   1,   2,   0,   1,   0,       1,   2,   0,   1,   1,   0,       1,  -5,   4,   0,   0,   0,
    1,  -2,   0,  -1,  -2,   0,       1,   5,   0,  -2,   1,   0,       1,   1,   2,  -2,   0,   0,
    1,   1,  -2,   2,   0,   0,       1,  -2,   2,   1,   1,   0,       1,   0,   3,  -1,   0,  -1,
    1,   2,  -3,   1,   0,   1,       1,  -2,  -2,   3,   0,   0,       1,  -1,   2,  -2,   0,   0,
    1,  -4,   3,   1,   0,  -1,       1,  -4,   0,   3,  -1,   0,       1,  -1,  -2,   2,  -1,   0,
    1,  -2,   0,   3,   0,   0,       1,   4,   0,  -3,   0,   0,       1,   0,   1,   1,   0,  -1,
    1,   2,  -1,  -1,   0,   1,       1,   2,  -2,   1,  -1,   0,       1,   0,   0,  -1,  -2,   0,
    1,   2,   0,   1,   2,   0,       1,   2,  -2,  -1,  -1,   0,       1,   0,   0,   1,   2,   0,
    1,   0,   1,   0,   0,   0,       1,   2,  -1,   0,   0,   0,       1,   0,   2,  -1,  -1,   0,
    1,  -1,  -2,   0,  -2,   0,       1,  -3,   1,   0,   0,   1,       1,   3,  -2,   0,  -1,   0,
    1,  -1,  -1,   0,  -1,   1,       1,   4,  -2,  -1,   1,   0,       1,   2,   1,  -1,   0,  -1,
    1,   0,  -1,   1,   0,   1,       1,  -2,   4,  -1,   0,   0,       1,   4,  -4,   1,   0,   0,
    1,  -3,   1,   2,   0,  -1,       1,  -3,   3,   0,  -1,  -1,       1,   1,   2,   0,   2,   0,
    1,   1,  -2,   0,  -2,   0,       1,   3,   0,   0,   3,   0,       1,  -1,   2,   0,  -1,   0,
    1,  -2,   1,  -1,   0,   1,       1,   0,  -3,   1,   0,   1,       1,  -3,  -1,   2,   0,   1,
    1,   2,   0,  -1,   2,   0,       1,   6,  -2,  -1,   0,   0,       1,   2,   2,  -1,   0,   0,
    1,  -1,   1,   0,  -1,  -1,       1,  -2,   3,  -1,  -1,  -1,       1,  -1,   0,   0,   0,   2,
    1,  -5,   0,   4,   0,   0,       1,   1,   0,   0,   0,  -2,       1,  -2,   1,   1,  -1,  -1,
    1,   1,  -1,   0,   1,   1,       1,   1,   2,   0,   0,  -2,       1,  -3,   1,   1,   0,   0,
    1,  -4,   4,  -1,  -1,   0,       1,   1,   0,  -2,  -1,   0,       1,  -2,  -1,   1,  -1,   1,
    1,  -3,   2,   2,   0,   0,       1,   5,  -2,  -2,   0,   0,       1,   3,  -4,   2,   0,   0,
    1,   1,  -2,   0,   0,   2,       1,  -1,   4,  -2,   0,   0,       1,   2,   2,  -1,   1,   0,
    1,  -5,   2,   2,  -1,   0,       1,   1,  -3,   0,  -1,   1,       1,   1,   1,   0,   1,  -1,
    1,   6,  -2,  -1,   1,   0,       1,  -2,   2,  -1,  -2,   0,       1,   4,  -2,   1,   2,   0,
    1,  -6,   4,   1,   0,   0,       1,   5,  -4,   0,   0,   0,       1,  -3,   4,   0,   0,   0,
    1,   1,   2,  -2,   1,   0,       1,  -2,   1,   0,  -1,   0,       0,   2,   0,   0,   0,   0,
    0,   1,   0,  -1,   0,   0,       0,   0,   2,   0,   0,   0,       0,   0,   0,   0,   1,   0,
    0,   2,   0,   0,   1,   0,       0,   3,   0,  -1,   0,   0,       0,   1,  -2,   1,   0,   0,
    0,   2,  -2,   0,   0,   0,       0,   3,   0,  -1,   1,   0,       0,   0,   1,   0,   0,  -1,
    0,   2,   0,  -2,   0,   0,       0,   2,   0,   0,   2,   0,       0,   3,  -2,   1,   0,   0,
    0,   1,   0,  -1,  -1,   0,       0,   1,   0,  -1,   1,   0,       0,   4,  -2,   0,   0,   0,
    0,   1,   0,   1,   0,   0,       0,   0,   3,   0,   0,  -1,       0,   4,   0,  -2,   0,   0,
    0,   3,  -2,   1,   1,   0,       0,   3,  -2,  -1,   0,   0,       0,   4,  -2,   0,   1,   0,
    0,   0,   2,   0,   1,   0,       0,   1,   0,   1,   1,   0,       0,   4,   0,  -2,   1,   0,
    0,   3,   0,  -1,   2,   0,       0,   5,  -2,  -1,   0,   0,       0,   1,   2,  -1,   0,   0,
    0,   1,  -2,   1,  -1,   0,       0,   1,  -2,   1,   1,   0,       0,   2,  -2,   0,  -1,   0,
    0,   2,  -3,   0,   0,   1,       0,   2,  -2,   0,   1,   0,       0,   0,   2,  -2,   0,   0,
    0,   1,  -3,   1,   0,   1,       0,   0,   0,   0,   2,   0,       0,   0,   1,   0,   0,   1,
    0,   1,   2,  -1,   1,   0,       0,   3,   0,  -3,   0,   0,       0,   2,   1,   0,   0,  -1,
    0,   1,  -1,  -1,   0,   1,       0,   1,   0,   1,   2,   0,       0,   5,  -2,  -1,   1,   0,
    0,   2,  -1,   0,   0,   1,       0,   2,   2,  -2,   0,   0,       0,   1,  -1,   0,   0,   0,
    0,   5,   0,  -3,   0,   0,       0,   2,   0,  -2,   1,   0,       0,   1,   1,  -1,   0,  -1,
    0,   3,  -4,   1,   0,   0,       0,   0,   2,   0,   2,   0,       0,   2,   0,  -2,  -1,   0,
    0,   4,  -3,   0,   0,   1,       0,   3,  -1,  -1,   0,   1,       0,   0,   2,   0,   0,  -2,
    0,   3,  -3,   1,   0,   1,       0,   2,  -4,   2,   0,   0,       0,   4,  -2,  -2,   0,   0,
    0,   3,   1,  -1,   0,  -1,       0,   5,  -4,   1,   0,   0,       0,   3,  -2,  -1,  -1,   0,
    0,   3,  -2,   1,   2,   0,       0,   4,  -4,   0,   0,   0,       0,   6,  -2,  -2,   0,   0,
    0,   5,   0,  -3,   1,   0,       0,   4,  -2,   0,   2,   0,       0,   2,   2,  -2,   1,   0,
    0,   0,   4,   0,   0,  -2,       0,   3,  -1,   0,   0,   0,       0,   3,  -3,  -1,   0,   1,
    0,   4,   0,  -2,   2,   0,       0,   1,  -2,  -1,  -1,   0,       0,   2,  -1,   0,   0,  -1,
    0,   4,  -4,   2,   0,   0,       0,   2,   1,   0,   1,  -1,       0,   3,  -2,  -1,   1,   0,
    0,   4,  -3,   0,   1,   1,       0,   2,   0,   0,   3,   0,       0,   6,  -4,   0,   0,   0,
], dtype=int).reshape(-1, 6)

_TAMP = np.array([
   0.632208,  0.294107,  0.121046,  0.079915,  0.023818, -0.023589,  0.022994,
   0.019333, -0.017871,  0.017192,  0.016018,  0.004671, -0.004662, -0.004519,
   0.004470,  0.004467,  0.002589, -0.002455, -0.002172,  0.001972,  0.001947,
   0.001914, -0.001898,  0.001802,  0.001304,  0.001170,  0.001130,  0.001061,
  -0.001022, -0.001017,  0.001014,  0.000901, -0.000857,  0.000855,  0.000855,
   0.000772,  0.000741,  0.000741, -0.000721,  0.000698,  0.000658,  0.000654,
  -0.000653,  0.000633,  0.000626, -0.000598,  0.000590,  0.000544,  0.000479,
  -0.000464,  0.000413, -0.000390,  0.000373,  0.000366,  0.000366, -0.000360,
  -0.000355,  0.000354,  0.000329,  0.000328,  0.000319,  0.000302,  0.000279,
  -0.000274, -0.000272,  0.000248, -0.000225,  0.000224, -0.000223, -0.000216,
   0.000211,  0.000209,  0.000194,  0.000185, -0.000174, -0.000171,  0.000159,
   0.000131,  0.000127,  0.000120,  0.000118,  0.000117,  0.000108,  0.000107,
   0.000105, -0.000102,  0.000102,  0.000099, -0.000096,  0.000095, -0.000089,
  -0.000085, -0.000084, -0.000081, -0.000077, -0.000072, -0.000067,  0.000066,
   0.000064,  0.000063,  0.000063,  0.000063,  0.000062,  0.000062, -0.000060,
   0.000056,  0.000053,  0.000051,  0.000050,  0.368645, -0.262232, -0.121995,
  -0.050208,  0.050031, -0.049470,  0.020620,  0.020613,  0.011279, -0.009530,
  -0.009469, -0.008012,  0.007414, -0.007300,  0.007227, -0.007131, -0.006644,
   0.005249,  0.004137,  0.004087,  0.003944,  0.003943,  0.003420,  0.003418,
   0.002885,  0.002884,  0.002160, -0.001936,  0.001934, -0.001798,  0.001690,
   0.001689,  0.001516,  0.001514, -0.001511,  0.001383,  0.001372,  0.001371,
  -0.001253, -0.001075,  0.001020,  0.000901,  0.000865, -0.000794,  0.000788,
   0.000782, -0.000747, -0.000745,  0.000670, -0.000603, -0.000597,  0.000542,
   0.000542, -0.000541, -0.000469, -0.000440,  0.000438,  0.000422,  0.000410,
  -0.000374, -0.000365,  0.000345,  0.000335, -0.000321, -0.000319,  0.000307,
   0.000291,  0.000290, -0.000289,  0.000286,  0.000275,  0.000271,  0.000263,
  -0.000245,  0.000225,  0.000225,  0.000221, -0.000202, -0.000200, -0.000199,
   0.000192,  0.000183,  0.000183,  0.000183, -0.000170,  0.000169,  0.000168,
   0.000162,  0.000149, -0.000147, -0.000141,  0.000138,  0.000136,  0.000136,
   0.000127,  0.000127, -0.000126, -0.000121, -0.000121,  0.000117, -0.000116,
  -0.000114, -0.000114, -0.000114,  0.000114,  0.000113,  0.000109,  0.000108,
   0.000106, -0.000106, -0.000106,  0.000105,  0.000104, -0.000103, -0.000100,
  -0.000100, -0.000100,  0.000099, -0.000098,  0.000093,  0.000093,  0.000090,
  -0.000088,  0.000083, -0.000083, -0.000082, -0.000081, -0.000079, -0.000077,
  -0.000075, -0.000075, -0.000075,  0.000071,  0.000071, -0.000071,  0.000068,
   0.000068,  0.000065,  0.000065,  0.000064,  0.000064,  0.000064, -0.000064,
  -0.000060,  0.000056,  0.000056,  0.000053,  0.000053,  0.000053, -0.000053,
   0.000053,  0.000053,  0.000052,  0.000050, -0.066607, -0.035184, -0.030988,
   0.027929, -0.027616, -0.012753, -0.006728, -0.005837, -0.005286, -0.004921,
  -0.002884, -0.002583, -0.002422,  0.002310,  0.002283, -0.002037,  0.001883,
  -0.001811, -0.001687, -0.001004, -0.000925, -0.000844,  0.000766,  0.000766,
  -0.000700, -0.000495, -0.000492,  0.000491,  0.000483,  0.000437, -0.000416,
  -0.000384,  0.000374, -0.000312, -0.000288, -0.000273,  0.000259,  0.000245,
  -0.000232,  0.000229, -0.000216,  0.000206, -0.000204, -0.000202,  0.000200,
   0.000195, -0.000190,  0.000187,  0.000180, -0.000179,  0.000170,  0.000153,
  -0.000137, -0.000119, -0.000119, -0.000112, -0.000110, -0.000110,  0.000107,
  -0.000095, -0.000095, -0.000091, -0.000090, -0.000081, -0.000079, -0.000079,
   0.000077, -0.000073,  0.000069, -0.000067, -0.000066,  0.000065,  0.000064,
  -0.000062,  0.000060,  0.000059, -0.000056,  0.000055, -0.000051,
])


def _tdfrph(doodson_set, ymdhms):
    """
    Compute frequency [cycles/day] and phase [degrees] for each Doodson set
    at the given UTC time.

    Faithful Python port of tdfrph() inside the MATLAB hartid.m (SPOTL/UNAVCO).
    Uses the SPOTL convention: τ = 360°×(UT fraction of day) − D
    (NOT GMST−s), which matches the original FORTRAN SPOTL.

    Parameters
    ----------
    doodson_set : (K, 6) int array
    ymdhms      : array-like [year, month, day, hour, minute, second]

    Returns
    -------
    freq  : (K,) float  cycles per day
    phase : (K,) float  degrees
    """
    yr, mo, dy, hr, mi, se = [float(v) for v in ymdhms]

    # Integer Julian Day Number (noon of the given date), matching MATLAB
    # internalJulianDate: jD = ceil(juliandate([yr,mo,dy]))
    from .utils import julian_date
    jd_midnight = julian_date(yr, mo, dy, 0, 0, 0)   # e.g. 2458119.5
    jD = np.ceil(jd_midnight)                         # integer JDN (noon)

    # Fraction of UT day elapsed since the previous midnight
    frac = hr / 24.0 + mi / 1440.0 + se / 86400.0

    # ET-UTC correction in seconds (TT-UTC ≈ 69 s for 2018-era)
    delta = _etutc(yr + (frac + (jd_midnight - np.floor(jd_midnight) - 0.5)) /
                   (365.0 + _is_leapyear(int(yr))))

    # Julian centuries from J2000.0 (TT)
    jC = (jD - 0.5 + frac - 2451545.0 + delta / 86400.0) / 36525.0
    jC2 = jC * jC
    jC3 = jC2 * jC
    jC4 = jC2 * jC2

    # Fundamental arguments [degrees] — same polynomial coefficients as MATLAB
    # f[0]=l (lunar anomaly), f[1]=l' (solar anomaly), f[2]=F (arg lat),
    # f[3]=D (elongation),    f[4]=Ω  (ascending node)
    f = np.zeros(5)
    f[4] = 125.0445550100 - 1934.1362619722*jC + 0.0020756111*jC2 \
           + 2.1394e-6*jC3 + 1.65e-8*jC4                           # Ω
    f[3] = 297.8501954694 + 445267.1114469445*jC - 0.0017696111*jC2 \
           + 1.8314e-6*jC3 - 8.8e-9*jC4                            # D
    f[2] = 93.2720906200  + 483202.0174577222*jC - 0.003542*jC2 \
           - 2.881e-7*jC3  + 1.2e-9*jC4                            # F
    f[1] = 357.5291091806 + 35999.0502911389*jC  - 0.0001536667*jC2 \
           + 3.78e-8*jC3   - 3.2e-9*jC4                            # l'
    f[0] = 134.9634025100 + 477198.8675605000*jC  + 0.0088553333*jC2 \
           + 1.43431e-5*jC3 - 6.80e-8*jC4                          # l

    # Doodson arguments [degrees]: τ, s, h, p, N', ps
    d = np.zeros(6)
    d[0] = 360.0 * frac - f[3]                # τ = UT×360° − D
    d[1] = f[2] + f[4]                         # s = F + Ω
    d[2] = d[1] - f[3]                         # h = s − D
    d[3] = d[1] - f[0]                         # p = s − l
    d[4] = -f[4]                               # N' = −Ω
    d[5] = d[2] - f[1]                         # ps = h − l'

    # Rates of Doodson arguments [cycles/day], linear in jC
    fd = np.zeros(5)
    fd[4] = -0.0001470938 + 3e-10 * jC        # rate(Ω)
    fd[3] =  0.0338631920 - 3e-10 * jC        # rate(D)
    fd[2] =  0.0367481951 - 5e-10 * jC        # rate(F)
    fd[1] =  0.0027377786                      # rate(l')
    fd[0] =  0.0362916471 + 1.3e-9 * jC       # rate(l)

    dd = np.zeros(6)
    dd[0] = 1.0 - fd[3]                        # rate(τ)
    dd[1] = fd[2] + fd[4]                      # rate(s)
    dd[2] = dd[1] - fd[3]                      # rate(h)
    dd[3] = dd[1] - fd[0]                      # rate(p)
    dd[4] = -fd[4]                             # rate(N')
    dd[5] = dd[2] - fd[1]                      # rate(ps)

    ids = doodson_set.astype(float)
    freq  = ids @ dd                            # (K,) cycles/day
    phase = (ids @ d) % 360.0                  # (K,) degrees

    return freq, phase


def _is_leapyear(year):
    return ((year % 4 == 0) and (year % 100 != 0)) or (year % 400 == 0)


def _etutc(year_decimal):
    """
    ET minus UTC in seconds (≈ TT−UTC for modern dates).
    Simplified version of the MATLAB etutc() function.
    Uses the IERS leap-second table for 1972-onwards and a polynomial
    for earlier dates.
    """
    # Leap-second epochs and cumulative TAI-UTC offsets after each insertion
    # (from IERS: https://www.iers.org/IERS/EN/Publications/Bulletins/bulletins.html)
    # Format: (year_decimal_of_insertion, TAI_minus_UTC_after)
    leap_seconds = [
        (1972.0,  10), (1972.5,  11), (1973.0,  12), (1974.0,  13),
        (1975.0,  14), (1976.0,  15), (1977.0,  16), (1978.0,  17),
        (1979.0,  18), (1980.0,  19), (1981.5,  20), (1982.5,  21),
        (1983.5,  22), (1985.5,  23), (1988.0,  24), (1990.0,  25),
        (1991.0,  26), (1992.5,  27), (1993.5,  28), (1994.5,  29),
        (1996.0,  30), (1997.5,  31), (1999.0,  32), (2006.0,  33),
        (2009.0,  34), (2012.5,  35), (2015.5,  36), (2017.0,  37),
    ]
    # TT - TAI = 32.184 s (constant)
    tt_tai = 32.184

    if year_decimal >= 1972.0:
        tai_utc = 10  # starting value
        for epoch, val in leap_seconds:
            if year_decimal >= epoch:
                tai_utc = val
        return tai_utc + tt_tai

    # Pre-1972: simple polynomial approximation (Morrison & Stephenson 2004)
    t = year_decimal - 1820.0
    return -20.0 + 32.0 * (t / 100.0)**2


def hartid(tide_struct, field, n_terms, sample_interval, start_time,
           time_format='ymdhms', type_select=None):
    """
    Build a tidal time series from a list of TideEntry objects.

    Parameters
    ----------
    tide_struct      : list of TideEntry
    field            : str  Field name to extract (e.g. 'gravLoadTide', 'strain')
    n_terms          : int  Number of time samples
    sample_interval  : float  Sample interval [seconds]
    start_time       : array-like  Start time
    time_format      : str  'ymdhms', 'ymd', or 'unix'
    type_select      : str or None  Filter by TideEntry.Type

    Returns
    -------
    time_series : (n_terms, S*C) float array
        S = number of stations, C = components per station.

    If called with return_time=True (use hartid_with_time instead), also
    returns the time axis in seconds from start.
    """
    # --- Parse start time ---
    ymdhms = _parse_time(start_time, time_format)

    if not tide_struct:
        raise ValueError("tide_struct is empty")

    # Type selection
    if type_select:
        tide_struct = [te for te in tide_struct
                       if te.Type.lower() == type_select.lower()]
        if not tide_struct:
            raise ValueError(f"No TideEntry with Type={type_select!r}")
    else:
        types = {te.Type for te in tide_struct}
        if len(types) > 1:
            raise ValueError(
                f"Mixed types in tide_struct: {types}. "
                "Pass type_select to choose one.")

    # Ensure Greenwich phase for time series
    tide_struct = tide_phase_rotation(tide_struct, 'g')

    time_list = np.arange(n_terms) * float(sample_interval)

    doodson_nums = np.array([te.DoodsonNum for te in tide_struct])  # (K, 6)

    # Build amplitude matrix: ampIn[k, :] = flattened value for constituent k
    amp_in_rows = []
    for te in tide_struct:
        val = getattr(te, field, None)
        if val is None:
            raise AttributeError(
                f"Field {field!r} not found in TideEntry; "
                f"available: {list(vars(te).keys())}")
        val = np.atleast_1d(val).ravel()
        amp_in_rows.append(val)
    max_len = max(len(r) for r in amp_in_rows)
    amp_in = np.zeros((len(tide_struct), max_len), dtype=complex)
    for ii, row in enumerate(amp_in_rows):
        amp_in[ii, :len(row)] = row

    # Interpolate over the full harmonic set
    freq_idd, amp_idd = _get_harmonic_freq_amp(doodson_nums, amp_in, ymdhms)

    # cycles/day -> radians/second
    omega = freq_idd * 2 * np.pi / 86400.0  # (K_idd,)

    # time series = sum_k Re(amp[k] * exp(i*omega[k]*t))
    # shape (n_terms, max_len)
    phase_mat = np.outer(omega, time_list)          # (K_idd, n_terms)
    time_series = np.real(amp_idd.T @ np.exp(1j * phase_mat)).T  # (n_terms, max_len)

    return time_series


def hartid_with_time(tide_struct, field, n_terms, sample_interval, start_time,
                     time_format='ymdhms', type_select=None):
    """Like hartid() but also returns the time axis."""
    ts = hartid(tide_struct, field, n_terms, sample_interval, start_time,
                time_format, type_select)
    t  = np.arange(n_terms) * float(sample_interval)
    return t, ts


# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------

def _parse_time(start_time, fmt):
    fmt = fmt.lower()
    start_time = np.atleast_1d(np.asarray(start_time, dtype=float))
    if fmt == 'unix':
        from datetime import datetime, timezone
        dt = datetime.fromtimestamp(float(start_time[0]), tz=timezone.utc)
        return [dt.year, dt.month, dt.day, dt.hour, dt.minute, dt.second]
    elif fmt == 'ymd':
        v = start_time.ravel()
        if len(v) == 3:
            return [v[0], v[1], v[2], 0, 0, 0]
        raise ValueError("ymd format requires [year, month, day]")
    elif fmt == 'ymdhms':
        v = start_time.ravel()
        if len(v) == 6:
            return list(v)
        raise ValueError("ymdhms format requires [Y,M,D,H,Mi,S]")
    else:
        raise ValueError(f"Unknown time format: {fmt!r}")


def _get_harmonic_freq_amp(doodson_nums, amp_in, ymdhms):
    """
    Spline-interpolate the input amplitudes to the full IDD harmonic set.

    Returns
    -------
    freq_out : (K_out,) float  frequencies [cycles/day]
    amp_out  : (K_out, C) complex  interpolated complex amplitudes
    """
    n_amp_cols = amp_in.shape[1]

    freq_idd, phase_idd = _tdfrph(_IDD, ymdhms)

    # Match input Doodson sets to IDD
    is_set  = np.zeros(len(doodson_nums), dtype=bool)
    location = np.zeros(len(doodson_nums), dtype=int)
    for ii, ds in enumerate(doodson_nums):
        match = np.where((_IDD == ds).all(axis=1))[0]
        if len(match):
            is_set[ii]   = True
            location[ii] = match[0]
        else:
            warnings.warn(
                f"Doodson set {ds.tolist()} not found in IDD and was ignored.",
                stacklevel=4)

    if not is_set.any():
        return np.zeros(0), np.zeros((0, n_amp_cols), dtype=complex)

    idx_in   = np.where(is_set)[0]
    loc_in   = location[idx_in]
    amp_used = amp_in[idx_in]
    freq_in  = freq_idd[loc_in]

    admittance = amp_used / np.abs(_TAMP[loc_in, np.newaxis])

    sort_idx   = np.argsort(freq_in)
    freq_sorted = freq_in[sort_idx]
    admit_sorted = admittance[sort_idx]

    # Phase pre-factor (complex unit vector from driving force)
    cp = np.exp(1j * phase_idd * np.pi / 180.0)

    break_freq = [-np.inf, 0.5, 1.5, 2.5, 3.5]
    freq_out  = []
    amp_out   = []

    for band in range(4):
        in_band = ((freq_sorted >= break_freq[band]) &
                   (freq_sorted  < break_freq[band + 1]))
        idd_band = ((freq_idd   >= break_freq[band]) &
                    (freq_idd    < break_freq[band + 1]))

        fi_band  = freq_sorted[in_band]
        ad_band  = admit_sorted[in_band]
        fi_idd   = freq_idd[idd_band]
        cp_idd   = cp[idd_band]
        t_idd    = _TAMP[idd_band]

        n_in = in_band.sum()
        if n_in == 0 or len(fi_idd) == 0:
            continue

        # Sort IDD harmonics by frequency — MATLAB does this explicitly
        # (via [~,order]=sort(...); indexIDD=indexIDD(order)) so that
        # fi_idd_sorted, cp_idd, and t_idd are all in the same order.
        idd_sort = np.argsort(fi_idd)
        fi_idd_sorted = fi_idd[idd_sort]
        cp_idd        = cp_idd[idd_sort]
        t_idd         = t_idd[idd_sort]

        if n_in == 1:
            ad_interp = np.tile(ad_band, (len(fi_idd), 1))
        elif n_in <= 3:
            # Linear interpolation (piecewise), with flat extrapolation
            ad_interp = np.zeros((len(fi_idd), n_amp_cols), dtype=complex)
            for jj in range(n_amp_cols):
                ad_interp[:, jj] = np.interp(fi_idd_sorted, fi_band,
                                              ad_band[:, jj],
                                              left=ad_band[0, jj],
                                              right=ad_band[-1, jj])
        else:
            # Cubic spline with MATLAB-compatible clamped endpoints.
            # MATLAB's splineWrapper estimates endpoint derivatives with a
            # quadratic fit through the first/last 3 input points (the 'q'
            # inline in hartid.m):  q(u1,x1,u2,x2) = (u1/x1^2-u2/x2^2)/(1/x1-1/x2)
            # This prevents the wild Runge oscillation that 'natural' BCs
            # produce when one constituent has very large admittance.
            def _q(y, x):
                """Estimate derivative at x[0] via quadratic fit through x[0:3]."""
                u1 = y[1] - y[0];  dx1 = x[1] - x[0]
                u2 = y[2] - y[0];  dx2 = x[2] - x[0]
                return (u1/dx1**2 - u2/dx2**2) / (1.0/dx1 - 1.0/dx2)

            ad_interp = np.zeros((len(fi_idd), n_amp_cols), dtype=complex)
            idd_range = (fi_idd_sorted >= fi_band[0]) & (fi_idd_sorted <= fi_band[-1])
            for jj in range(n_amp_cols):
                y = ad_band[:, jj]
                try:
                    # Compute clamped endpoint slopes (real and imag separately)
                    q1_re = _q(y.real, fi_band);  q1_im = _q(y.imag, fi_band)
                    q2_re = _q(y.real[::-1], fi_band[::-1])  # derivative at end
                    q2_im = _q(y.imag[::-1], fi_band[::-1])
                    bc_re = ((1, q1_re), (1, q2_re))
                    bc_im = ((1, q1_im), (1, q2_im))
                    cs_re = CubicSpline(fi_band, y.real, bc_type=bc_re)
                    cs_im = CubicSpline(fi_band, y.imag, bc_type=bc_im)
                    ad_interp[idd_range, jj] = (cs_re(fi_idd_sorted[idd_range])
                                                 + 1j * cs_im(fi_idd_sorted[idd_range]))
                except Exception:
                    ad_interp[idd_range, jj] = np.interp(
                        fi_idd_sorted[idd_range], fi_band, y)
                # Flat extrapolation outside input range (same as MATLAB)
                below = fi_idd_sorted < fi_band[0]
                above = fi_idd_sorted > fi_band[-1]
                ad_interp[below, jj] = y[0]
                ad_interp[above, jj] = y[-1]

        # Reconstruct complex amplitude — matches MATLAB exactly:
        # ampOut = admitBand .* preFactor(band) .* (tamp .* cp)
        # preFactor: [-1, 1i, 1, 1] for bands [long-period, diurnal, semi, ter]
        # Note: tamp is signed (not |tamp|), and cp carries the equilibrium phase.
        pre = [-1.0, 1j, 1.0, 1.0][band]
        band_amp = ad_interp * pre * (t_idd * cp_idd)[:, np.newaxis]

        freq_out.append(fi_idd_sorted)
        amp_out.append(band_amp)

    if not freq_out:
        return np.zeros(0), np.zeros((0, n_amp_cols), dtype=complex)

    freq_out = np.concatenate(freq_out)
    amp_out  = np.vstack(amp_out)
    return freq_out, amp_out
