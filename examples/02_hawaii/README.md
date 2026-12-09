# Example 2: Hawaii

Tidal stress tensor at a buried receiver location on Hawaii (Big Island).

## Setup

| Parameter | Value |
|-----------|-------|
| Location | 19.806°N, 155.490°W, 23.82 km depth |
| Time range | 1999-01-01 onwards |
| Sample interval | 900 s (15 min) |
| Total samples | 736,320 |
| Earth model | Harkrider ocean (gbocen) |
| Lamé parameters | μ = 2.66×10¹⁰ Pa, λ = 3.42×10¹⁰ Pa |
| World tide model | `.osu.tpxo72.2010` |
| Local tide model | `.osu.hawaii.2010` |
| Polygon | `poly.hawaii` |

Note: this example uses **μ and λ directly** rather than μ and ν, reflecting
different crustal properties at the Hawaii location.

## Running

**MATLAB/Octave:**
```bash
cd matlab/
octave for_aaron.m
```

**Python:**
```bash
python python/for_aaron.py
```

## Output

File: `tides_for_aaron_hawaii_24_python.txt`

Columns: `EE  NN  ZZ  EN  EZ  NZ` [Pa]  *(note: ZZ is column 3, EN is column 4)*

## Validation

Python output matches MATLAB to std ratio **1.0000** and
correlation **> 0.9997** across all 6 stress components.

```
Column std ratios (Python / MATLAB):
  EE: 1.0000   NN: 1.0000   ZZ: 0.9995
  EN: 0.9998   EZ: 0.9995   NZ: 0.9999
```
