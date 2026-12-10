# Example 1: Mendocino Triple Junction (MTJ)

Tidal stress tensors for Low Frequency Earthquake (LFE) families at the Mendocino Triple Junction, northern California. Results from this code were used in:

> Shelly, D. R., Thomas, A. M., Materna, K. Z., & Skoumal, R. J. (2026). Low-frequency earthquakes track the motion of a captured slab fragment. *Science*, 294–297. https://doi.org/10.1126/science.ado5684

That study computed tidal stress at LFE families near the southern edge of the subducting Gorda slab, then used the phase of tidal modulation to constrain fault slip orientation. Strong tidal modulation consistent with strike-slip motion on a NE-dipping plane supported the hypothesis that the LFEs reflect slip on a former Farallon slab fragment captured by the Pacific plate.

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

**MATLAB/Octave** (from `matlab/code/`):
```bash
octave for_mtj.m
```

**Python** (from repo root):
```bash
python python/for_mtj.py
```

## Output

One file per LFE family: `mtj_<family>.dat`

Columns: `EE  NN  NE  EZ  NZ  ZZ` [Pa]

Each file has an 8-line header (lines starting with `#`) with metadata: family ID, location, time axis, Lamé parameters, tide models, and Green's function filename.

## Validation

Python output matches MATLAB/Octave to std ratio **1.0000** and correlation **> 0.9997** across all 6 stress components (verified on family 1, 245,472 samples).
