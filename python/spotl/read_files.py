"""
read_files.py - File readers for tide models, Green's functions, and polygons.

Python equivalents of:
    readTideModelFile.m
    readGreensFunctionFile.m
    readPolygonFile.m
"""

import os
import re
import warnings
import numpy as np
from pathlib import Path


# ---------------------------------------------------------------------------
# Polygon file
# ---------------------------------------------------------------------------

def read_polygon_file(file=None):
    """
    Read a SPOTL polygon file.

    Parameters
    ----------
    file : None, str (filename), or dict (polygon structure)
        None  -> return empty polygon structure
        str   -> read that polygon file
        dict  -> validate and return as-is

    Returns
    -------
    polygon : dict with keys:
        'file'    - filename string
        'name'    - polygon name from file
        'default' - '+' (include) or '-' (exclude) or '!' (empty)
        'points'  - (N, 2) float array [longitude, latitude]
    """
    empty = {'file': 'None', 'name': None, 'default': '!',
             'points': np.zeros((0, 2))}

    if file is None or (isinstance(file, str) and file == ''):
        return empty

    if isinstance(file, dict):
        expected = {'file', 'name', 'default', 'points'}
        if set(file.keys()) != expected:
            raise ValueError(f"Not a valid polygon structure: keys={set(file.keys())}")
        return file

    if not isinstance(file, str):
        raise TypeError("polygon file must be a filename string or dict")

    # Try a few filename variants
    paths_to_try = [file, f"poly.{file}"]
    fpath = None
    for p in paths_to_try:
        if os.path.isfile(p):
            fpath = p
            break
    if fpath is None:
        raise FileNotFoundError(f"Polygon file not found: {file!r}")

    with open(fpath, 'r') as f:
        lines = [l.rstrip('\n') for l in f.readlines()]

    # Remove blank lines
    lines = [l for l in lines if l.strip()]

    idx = 0
    _descriptor = lines[idx]; idx += 1
    n_poly = int(lines[idx].strip()); idx += 1
    if n_poly != 1:
        warnings.warn(f"Multiple polygons found in {file}; only the first is used.")

    name    = lines[idx].strip(); idx += 1
    n_pts   = int(lines[idx].strip()); idx += 1
    default = lines[idx].strip(); idx += 1

    points = np.zeros((n_pts, 2))
    for ii in range(n_pts):
        vals = list(map(float, lines[idx].split()))
        if len(vals) != 2:
            raise ValueError(f"Invalid lon/lat pair in {file}: {lines[idx]!r}")
        points[ii] = vals
        idx += 1

    return {'file': file, 'name': name, 'default': default, 'points': points}


# ---------------------------------------------------------------------------
# Green's function file
# ---------------------------------------------------------------------------

def read_greens_function_file(file):
    """
    Read a SPOTL Green's function file.

    Parameters
    ----------
    file : str (filename) or list of dicts (already-loaded structure)

    Returns
    -------
    green : list of dicts, each with keys:
        filename, description, ngreen, num, ntot, ngr,
        rin, rout, spc, fingrd, data
    """
    if isinstance(file, (list, dict)):
        # Validate
        required = {'filename', 'description', 'ngreen', 'num',
                    'ntot', 'ngr', 'rin', 'rout', 'spc', 'fingrd', 'data'}
        entries = [file] if isinstance(file, dict) else file
        for e in entries:
            if not required.issubset(e.keys()):
                raise ValueError("Invalid Green's function structure")
        return entries

    if not os.path.isfile(file):
        raise FileNotFoundError(f"Green's function file not found: {file!r}")

    with open(file, 'r') as f:
        raw_lines = f.readlines()

    # Filter blank lines for sectioned reading, but we need to be careful:
    # blank lines may appear between sections.
    lines = iter(raw_lines)

    def next_non_blank():
        while True:
            try:
                line = next(lines).rstrip('\n')
                if line.strip():
                    return line
            except StopIteration:
                return None

    description = next_non_blank().strip()
    sections = []

    while True:
        header_line = next_non_blank()
        if header_line is None:
            break
        tokens = header_line.split()
        if len(tokens) != 8:
            break

        sec = {
            'filename':    file,
            'description': description,
            'ngreen': int(tokens[0]),
            'num':    int(tokens[1]),
            'ntot':   int(tokens[2]),
            'ngr':    int(tokens[3]),
            'rin':    float(tokens[4]),
            'rout':   float(tokens[5]),
            'spc':    float(tokens[6]),
            'fingrd': tokens[7].upper(),
        }

        data = np.zeros((sec['ngr'], sec['ngreen']))
        for jj in range(sec['ngr']):
            data_line = next_non_blank()
            if data_line is None:
                raise ValueError(
                    f"Unexpected end of file in {file!r} at section {sec['num']}, row {jj}")
            data[jj] = list(map(float, data_line.split()))
        sec['data'] = data
        sections.append(sec)

    # Consistency checks
    for sec in sections:
        m, n = sec['data'].shape
        if m != sec['ngr'] or n != sec['ngreen']:
            raise ValueError(
                f"Section {sec['num']} data shape mismatch: "
                f"expected ({sec['ngr']}, {sec['ngreen']}), got ({m}, {n})")
        expected_rout = sec['rin'] + sec['spc'] * (sec['ngr'] - 1)
        if abs(expected_rout - sec['rout']) > 1e-5:
            raise ValueError(
                f"Section {sec['num']}: rout - rin != spc*(ngr-1)")

    ntot = {s['ntot'] for s in sections}
    if len(ntot) != 1 or list(ntot)[0] != len(sections):
        raise ValueError(
            f"Green's function file {file!r} has {len(sections)} sections "
            f"but ntot={ntot}")

    return sections


# ---------------------------------------------------------------------------
# Tide model file
# ---------------------------------------------------------------------------

def read_tide_model_file(tide_file):
    """
    Read one or more SPOTL tide model files.

    Parameters
    ----------
    tide_file : str, list of str, or dict/list of dicts (already loaded)
        If str ends with a Darwin label (e.g. 'm2.csr4tr') only that one
        file is loaded.  If only a base name is given (e.g. 'csr4tr'), all
        Darwin components of that model are loaded.

    Returns
    -------
    tide_model : list of dicts, each with keys:
        Name, file, Darwin, DoodsonNum, NSEWBoundry, dims, tideval
    """
    # Already loaded
    if isinstance(tide_file, dict):
        _check_tide_model(tide_file)
        return [tide_file]
    if isinstance(tide_file, list):
        if tide_file and isinstance(tide_file[0], dict):
            for tm in tide_file:
                _check_tide_model(tm)
            return tide_file
        # List of filename strings
        result = []
        for f in tide_file:
            result.extend(read_tide_model_file(f))
        return result

    if not isinstance(tide_file, str):
        raise TypeError(f"tide_file must be a string; got {type(tide_file)}")

    # Strip extension for base-name detection
    base, ext = os.path.splitext(tide_file)
    if ext.lower() not in ('.txt', '.mat', ''):
        base = tide_file  # extension is part of the name
        ext  = ''

    # Determine whether the user gave a full Darwin name or just a model base
    # Convention: Darwin prefix is typically one or two characters before '.'
    # e.g. 'm2.csr4tr.txt' -> Darwin='m2', model_base='csr4tr'
    # We decide: if 'base' has a leading Darwin label separated by '.'
    name_parts = os.path.basename(base).split('.')
    is_full_name = (len(name_parts) >= 2)

    if is_full_name:
        # Try to load exactly that file
        for candidate in [tide_file, base + '.txt', base]:
            if os.path.isfile(candidate):
                return [_read_single_tide_model(candidate)]
        raise FileNotFoundError(f"Tide model file not found: {tide_file!r}")
    else:
        # Load all files whose name matches '*.<base>.txt'
        directory = os.path.dirname(tide_file) or '.'
        model_name = name_parts[0]
        pattern = re.compile(r'^[a-z0-9]+\.' + re.escape(model_name) + r'\.txt$',
                              re.IGNORECASE)
        matches = sorted([
            os.path.join(directory, fn)
            for fn in os.listdir(directory)
            if pattern.match(fn)
        ])
        if not matches:
            # Fallback: try single file without Darwin prefix
            candidate = os.path.join(directory, model_name + '.txt')
            if os.path.isfile(candidate):
                return [_read_single_tide_model(candidate)]
            raise FileNotFoundError(
                f"No tide model files found matching '*{model_name}' in {directory!r}")
        return [_read_single_tide_model(m) for m in matches]


def _check_tide_model(tm):
    required = {'Name', 'file', 'Darwin', 'DoodsonNum',
                 'NSEWBoundry', 'dims', 'tideval'}
    if not required.issubset(tm.keys()):
        raise ValueError(f"Invalid tide model structure; missing: "
                         f"{required - set(tm.keys())}")


def _next_non_blank(lines_iter):
    """Return next non-blank stripped line, or None at EOF."""
    for line in lines_iter:
        s = line.strip()
        if s:
            return s
    return None


def _read_single_tide_model(filepath):
    """
    Read one SPOTL tide model text file.

    File format (from the SPOTL distribution):
    Line 1:  Name / description string
    Actual SPOTL file format
    ------------------------
    Line 1: Darwin symbol  (e.g. "M2")
    Line 2: Doodson numbers — 6 integers
    Line 3: North bound encoded as two integers: int_part  frac_part
            -> North = int_part + frac_part / 1000
    Line 4: South (same encoding)
    Line 5: East  (same encoding)
    Line 6: West  (same encoding)
    Line 7: dims[0]  dims[1]   where dims[0]=NILat, dims[1]=NILon
    Line 8: Description / name string
    Lines 9+: N = NILat*NILon integers (real part), then N integers (imag part)
              Values in units of 0.001 mm; multiply by 0.001 to get mm.

    NSEWBoundry = [North, South, East, West] — the outer grid-cell edges
    (each actual cell centre is half a grid step inside these bounds).
    """
    with open(filepath, 'r') as f:
        all_lines = f.readlines()

    lines_iter = iter(all_lines)

    def _next():
        return _next_non_blank(lines_iter)

    darwin  = _next().strip()
    doodson = np.array(list(map(int, _next().split())), dtype=int)

    def _decode_bound(line):
        """int_part + frac_part/1000"""
        parts = list(map(int, line.split()))
        return parts[0] + parts[1] / 1000.0

    north = _decode_bound(_next())
    south = _decode_bound(_next())
    east  = _decode_bound(_next())
    west  = _decode_bound(_next())

    dims_line = _next().split()
    ni_lat, ni_lon = int(dims_line[0]), int(dims_line[1])
    dims = np.array([ni_lat, ni_lon], dtype=int)

    name = _next().strip()

    # Read all remaining integers (real block then imaginary block)
    N = ni_lat * ni_lon
    nums = []
    for line in lines_iter:
        nums.extend(map(int, line.split()))

    nums = np.array(nums, dtype=float)
    if len(nums) < 2 * N:
        raise ValueError(
            f"Tide model file {filepath!r}: expected {2*N} data values, "
            f"got {len(nums)}")

    # Store as 1-D complex array (like MATLAB tideval), scaled to mm
    tideval = 0.001 * (nums[:N] + 1j * nums[N:2*N])

    return {
        'Name':        name,
        'file':        filepath,
        'Darwin':      darwin,
        'DoodsonNum':  doodson,
        'NSEWBoundry': np.array([north, south, east, west]),  # [N, S, E, W]
        'dims':        dims,     # [NILat, NILon]
        'tideval':     tideval,  # (NILat*NILon,) complex, row-major lat→lon
    }
