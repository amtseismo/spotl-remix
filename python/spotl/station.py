"""
station.py - Station structure creation and manipulation.

Python equivalent of makeStation.m
"""

import numpy as np
from dataclasses import dataclass, field
from typing import Union, List, Optional


@dataclass
class Station:
    """
    A station structure holding geographic information for one or more sites.

    Fields
    ------
    Name   : str or list of str
    Lat    : ndarray  (N,)  Geodetic latitude  [degrees]
    Long   : ndarray  (N,)  Longitude          [degrees, east positive]
    Height : ndarray  (N,)  Height above ellipsoid [metres]
    """
    Name:   Union[str, List[str]]
    Lat:    np.ndarray
    Long:   np.ndarray
    Height: np.ndarray

    def __post_init__(self):
        self.Lat    = np.atleast_1d(np.asarray(self.Lat,    dtype=float)).ravel()
        self.Long   = np.atleast_1d(np.asarray(self.Long,   dtype=float)).ravel()
        self.Height = np.atleast_1d(np.asarray(self.Height, dtype=float)).ravel()
        if not (len(self.Lat) == len(self.Long) == len(self.Height)):
            raise ValueError("Lat, Long, and Height must have the same length.")
        if isinstance(self.Name, list) and len(self.Name) == 1:
            self.Name = self.Name[0]

    def __len__(self):
        return len(self.Lat)

    def __getitem__(self, index):
        """Return a sub-station by integer index or slice."""
        if isinstance(self.Name, list):
            name = [self.Name[i] for i in (index if hasattr(index, '__iter__') else [index])]
        else:
            name = self.Name
        return Station(
            Name=name,
            Lat=self.Lat[index],
            Long=self.Long[index],
            Height=self.Height[index],
        )


def make_station(name_or_station=None, lat=None, long=None, height=None,
                 index=None):
    """
    Create, check, or sub-index a Station object.

    Parameters
    ----------
    make_station(name, lat, long, height)
        Create a new Station.

    make_station(station)
        Validate and return an existing Station (or list/array of Stations
        concatenated into one).

    make_station(station, index)
        Return station sub-indexed by integer index, slice, or name string.

    Returns
    -------
    Station
    """
    # --- make_station(station) or make_station(station, index) ---
    if isinstance(name_or_station, Station):
        stn = name_or_station
        if index is None:
            return stn
        # Sub-index
        if isinstance(index, str):
            if index.lower() == 'all':
                return stn
            # Prefix match
            names = stn.Name if isinstance(stn.Name, list) else [stn.Name]
            idx = [i for i, n in enumerate(names) if n.startswith(index)]
            if not idx:
                raise ValueError(f"No station names starting with '{index}'")
        elif isinstance(index, (list, np.ndarray)):
            idx = list(index)
        else:
            idx = [index]
        return stn[idx]

    # --- make_station(name, lat, long, height) ---
    if lat is None:
        raise TypeError("make_station requires name, lat, long, height arguments.")
    return Station(
        Name=name_or_station,
        Lat=np.asarray(lat,    dtype=float),
        Long=np.asarray(long,  dtype=float),
        Height=np.asarray(height, dtype=float),
    )
