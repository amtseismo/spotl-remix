# Example 3: Cascadia Subduction Zone

Tidal stress computation for low-frequency earthquake (LFE) families along the Cascadia subduction zone, reproducing the analysis of **Royer et al. (2015)**.

## Published Result

> Royer, A. A., Thomas, A. M., & Bostock, M. G. (2015). Tidal modulation and triggering of low-frequency earthquakes in northern Cascadia. *Journal of Geophysical Research: Solid Earth*, 120(10), 6960–6979. https://doi.org/10.1029/2015JB012161

Royer et al. (2015) computed tidally induced stresses at 130 LFE family locations along the Cascadia subduction zone and demonstrated that LFEs are preferentially triggered during periods of tidal loading consistent with fault slip.

![Tidal stress time series for three Cascadia LFE families](cascadia_timeseries_2007.png)

*Tidally induced stress (EE, NN, EZ) for three representative LFE families during Sep 20–27 2005. Amplitudes of ~1.75–1.80 kPa are dominated by the semidiurnal M2 tide.*

## Parameters

| Parameter | Value |
|-----------|-------|
| Time period | 2003-01-01 to 2006-06-30 |
| Sample interval | 900 s (15 min) |
| μ (shear modulus) | 3×10¹⁰ Pa |
| ν (Poisson's ratio) | 0.25 |
| World tide model | `m2.osu.tpxo72atlas.2011.txt` + 7 harmonics |
| Local tide model | `m2.osu.usawest.2010.txt` + 7 harmonics |
| Polygon | `poly.westcoastusa` |
| LFE catalog | Bostock et al. (2012); 130 families |

## Usage

**Python:**
```bash
cd examples/03_cascadia
python for_cascadia.py
```

This reads LFE locations from `lfe_locations.npy` and writes one output file per family (`cascadia_0.dat` … `cascadia_129.dat`). Each file contains 6 stress components (EE, NN, NE, EZ, NZ, ZZ) in Pa at 15-minute intervals.

**MATLAB/Octave:**
```matlab
cd matlab/code
for_cascadia
```

**Plot a sample time window:**
```bash
python plot_cascadia_timeseries.py
```

Produces `cascadia_timeseries_2007.png` showing EE, NN, and EZ stress for three representative families. Edit `EP_START` and `EP_END` in the script to choose any window within the data range (2003-01-01 to 2006-06-30).

## Output Format

Each `cascadia_<N>.dat` file has an 8-line header followed by columns:

```
# SPOTL tidal stress computation
# Family: <N>
# Location: lat lon depth_km
# ...
# Columns: EE  NN  NE  EZ  NZ  ZZ  (Pa)
```

## Notes

- Depths are taken from the relocated LFE catalog; the Boussinesq half-space solution is used for near-field Green's functions at Δ < 10°
- The fault-normal stress (UDSS/FNS) requires the slab interface geometry (strike, dip, rake) which varies spatially and is not included here; raw stress tensor components are provided instead
- Family IDs in `lfe_locations.npy` correspond to the relocation catalog and may differ from family numbering in Bostock et al. (2012)
