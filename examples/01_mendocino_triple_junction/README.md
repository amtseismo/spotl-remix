# Example 1: Mendocino Triple Junction (MTJ)

Tidal stress tensors for Low Frequency Earthquake (LFE) families at the
Mendocino Triple Junction, northern California.

## Background

The Mendocino Triple Junction is where the Pacific, North American, and Gorda
plates meet offshore northern California. LFEs occur on the subducting Gorda
slab at depths of ~20–35 km. Tidal stress modulation of LFE rates has been
used to constrain fault properties and pore pressure.

## Setup

| Parameter | Value |
|-----------|-------|
| Time range | 2018-01-01 – 2025-01-01 |
| Sample interval | 900 s (15 min) |
| Samples per family | 245,472 |
| Earth model | Harkrider ocean (gbocen) |
| Lamé parameters | μ = 3×10¹⁰ Pa, ν = 0.25 |
| World tide model | `.osu.tpxo72atlas.2011` |
| Local tide model | `.osu.usawest.2010` |
| Polygon | `poly.westcoastusa` |

## Running

**MATLAB/Octave:**
```bash
cd matlab/
# Edit for_mtj.m to remove the feval dispatch (first 4 lines) for Octave
octave for_mtj.m
```

**Python:**
```bash
# Edit SPOTL_ROOT in python/for_mtj.py to point to your data directory
python python/for_mtj.py
```

## Output

One file per LFE family: `mtj_<family>.dat`

Columns: `EE  NN  NE  EZ  NZ  ZZ` [Pa]

Each file has an 8-line header (lines starting with `#`) with metadata:
family ID, location, time axis, Lamé parameters, tide models, and Green's
function filename.

## Validation

Python output matches MATLAB/Octave to std ratio **1.0000** and
correlation **> 0.9997** across all 6 stress components.

```
Column std ratios (Python / MATLAB):
  EE: 1.0000   NN: 0.9999   NE: 0.9999
  EZ: 1.0000   NZ: 0.9999   ZZ: 0.9997
```

## References

The MTJ LFE catalog and tidal stress methodology follow:

> Thomas, A. M., Bürgmann, R., Shelly, D. R., Beeler, N. M., & Rudolph, M. L.
> (2012). Tidal triggering of low frequency earthquakes near the epicentral
> region of the 2010 M w 7.2 El Mayor-Cucapah earthquake. *Geochemistry,
> Geophysics, Geosystems*, 13.
