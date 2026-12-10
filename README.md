# 🌊 SPOTL: The Remix

**A MATLAB and Python implementation of SPOTL (Some Programs for Ocean-Tide Loading) for computing tidal stress tensors at seismogenic depths.**

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.11+](https://img.shields.io/badge/python-3.11+-blue.svg)](https://www.python.org/)
[![Original SPOTL](https://img.shields.io/badge/based%20on-SPOTL%203.3-green.svg)](https://igppweb.ucsd.edu/~agnew/Spotl/spotlmain.html)


---

## About SPOTL

[SPOTL](https://igppweb.ucsd.edu/~agnew/Spotl/spotlmain.html) (Some Programs for Ocean-Tide Loading) is a package of Fortran programs written by **Duncan Carr Agnew** (Scripps Institution of Oceanography, UCSD) for computing the load tides produced on the solid Earth by the ocean tides. It is designed to be flexible in combining different tidal and loading models — a particular strength is the ability to combine local and regional models without complicated boundary definitions. The package integrates global ocean tide models (including TPXO7.2, FES2004, GOT4.p7, and many local OSU models) over the sea surface using Farrell (1972) elastic Green's functions to give displacement, gravity, tilt, and strain at the surface. It also includes programs to convert computed loads into harmonic constants and to generate time-domain tidal predictions, as well as direct computation of solid-Earth body tides. SPOTL is freely available and has been in continuous development since 1981; this repository is based on **Version 3.3** (2012).

---

## History

This repository has two parts:

**Part I — MATLAB port** (in `matlab/`)
The original SPOTL package is a suite of Fortran programs by **Duncan Carr Agnew** (Scripps Institution of Oceanography, UCSD). **Charlie Sievers** (UNAVCO) ported the core SPOTL functionality to MATLAB, including the Green's function integration, harmonic tide prediction, and body tide computation. Charlie's full MATLAB library is included here with his permission. **Amanda Thomas** (University of California, Davis) extended Charlie's MATLAB library to compute the full tidal stress tensor at buried receivers (the `get_tides.m` / `greens_func.m` additions) and applied it to tidal triggering problems at the Mendocino Triple Junction, Cascadia, and Hawaii.

**Part II — Python port** (in `python/`)
The Python package (`python/spotl/`) is a port of Charlie's MATLAB library and Amanda's extensions, written to replicate MATLAB results without requiring a MATLAB license. Python output agrees with MATLAB/Octave to better than 0.03% in amplitude and correlation > 0.9997 across all stress components in the published test cases. Small residual differences arise from differences in spline interpolation between scipy and MATLAB's cubic spline implementation, primarily affecting minor tidal constituents.

---

## How it works

![Boussinesq schematic](docs/images/boussinesq_schematic.png)

Ocean tides exert pressure loads on the seafloor. At a buried receiver (e.g. a low-frequency earthquake source at 20–35 km depth), those loads produce stress via two contributions:

1. **Ocean tide loading** — integrates global and regional ocean tide models over the sea surface using Farrell (1972) Green's functions, with a Boussinesq (1885) half-space correction for depth in the near field (angular distance < 10°)
2. **Body tides** — solid Earth tidal deformation using elastic Love numbers

The result is the six independent stress components in Pascals at 15-minute intervals.

---

## Example output

![Tidal stress time series](docs/images/tidal_stress_example.png)

*30 days of tidal stress at a Hawaii location (19.8°N, 155.5°W, 23.8 km depth). The dominant signal is semi-diurnal (M2, S2) with a diurnal modulation (K1, O1).*

---

## The depth Green's function

![Green's function](docs/images/greens_function.png)

*Near-field (distance < 10°) strain components from the Boussinesq half-space solution at z = 22 km depth. These replace the surface Farrell Green's functions for the near-field depth correction. See [`examples/04_boussinesq_greens/`](examples/04_boussinesq_greens/) for a step-by-step walkthrough.*

---

## Published results

This code has been used in the following publications:

| Study | Location | Reference |
|-------|----------|-----------|
| Tidal triggering of LFEs at the Mendocino Triple Junction | Northern California | Shelly et al. (2026), *Science* |
| Tidal triggering of LFEs in Hawaii | Big Island, Hawaii | Wech et al. (2020), *Science* |
| Tidal modulation of LFEs in Cascadia | Pacific Northwest | Royer et al. (2015), *JGR* |

---

## Repository structure

```
spotl-remix/
├── matlab/
│   └── code/                         Charlie Sievers' MATLAB SPOTL library
│       ├── nloadf.m                  Ocean load integration
│       ├── hartid.m                  Harmonic tide time series
│       ├── computeEarthTide.m        Body tide computation
│       ├── makeStation.m             Station struct constructor
│       ├── readGreensFunctionFile.m  Green's function reader
│       ├── readTideModelFile.m       Tide model reader
│       ├── readPolygonFile.m         Polygon reader
│       ├── combineTideStruct.m       Tide struct combination
│       ├── greens_func.m             Depth Green's function (Amanda)
│       ├── get_tides.m               Tidal stress driver (Amanda)
│       └── ...                       Full Charlie Sievers library
├── python/
│   └── spotl/                        Python port of the MATLAB library
│       ├── nloadf.py
│       ├── hartid.py
│       ├── greens_func.py
│       └── ...
├── data/
│   ├── tidmod/                       Ocean tide model files (OSU TPXO, Hawaii, US West Coast)
│   ├── green/                        Farrell Green's function files
│   ├── polys/                        Region polygon files
│   └── lndsea/                       Land-sea database
├── examples/
│   ├── 01_mendocino_triple_junction/ Shelly et al. (2026)
│   │   ├── for_mtj.py
│   │   └── README.md
│   ├── 02_hawaii/                    Wech et al. (2020)
│   │   ├── for_hawaii.py
│   │   └── README.md
│   ├── 03_cascadia/                  Royer et al. (2015)
│   │   ├── for_cascadia.py
│   │   ├── plot_cascadia_timeseries.py
│   │   └── README.md
│   └── 04_boussinesq_greens/         Step-by-step physics walkthrough
│       ├── boussinesq_demo.py
│       └── README.md
├── docs/
│   └── MatlabSPOTL.pdf               Charlie Sievers' MATLAB SPOTL documentation
├── environment.yml
└── make_readme_figures.py
```

---

## Installation

**Python:**
```bash
git clone https://github.com/amtseismo/spotl-remix.git
cd spotl-remix
conda env create -f environment.yml
conda activate spotl
```
No additional installation needed — the `spotl` package is included in `python/spotl/` and the driver scripts add it to the path automatically.

**MATLAB/Octave:**
No installation needed. Add `matlab/code/` to your MATLAB path:
```matlab
addpath('/path/to/spotl-remix/matlab/code')
```
Or use the included `addDirectoryToPathRecursive.m` helper.

---

## Quick start

**Python:**
```bash
cd examples/01_mendocino_triple_junction
python for_mtj.py          # Mendocino Triple Junction

cd examples/02_hawaii
python for_hawaii.py       # Hawaii

cd examples/03_cascadia
python for_cascadia.py     # Cascadia (needs lfe_locations.npy)
python plot_cascadia_timeseries.py
```

**MATLAB/Octave:**
```matlab
addpath('/path/to/spotl-remix/matlab/code')
for_mtj        % Mendocino Triple Junction
for_hawaii     % Hawaii
for_cascadia   % Cascadia
```

Output is one file per location with an 8-line metadata header and stress columns in Pascals.

---

## Reproducing the README figures

```bash
python make_readme_figures.py
```

---

## Citation

If you use this code, please cite the original SPOTL:

```bibtex
@techreport{agnew2012spotl,
  author      = {Agnew, Duncan C.},
  title       = {{SPOTL}: Some Programs for Ocean-Tide Loading},
  institution = {Scripps Institution of Oceanography},
  year        = {2012}
}

@article{agnew1997nloadf,
  author  = {Agnew, Duncan C.},
  title   = {{NLOADF}: a program for computing ocean-tide loading},
  journal = {Journal of Geophysical Research},
  volume  = {102},
  pages   = {5109--5110},
  year    = {1997}
}
```

The MATLAB port is due to Charlie Sievers (UNAVCO). The buried-receiver tidal stress extension and Python port are due to Amanda Thomas (University of California, Davis).

The Boussinesq buried-receiver solution:

```bibtex
@book{malvern1969mechanics,
  author    = {Malvern, Lawrence E.},
  title     = {Introduction to the Mechanics of a Continuous Medium},
  publisher = {Prentice-Hall},
  year      = {1969}
}
```

---

## License

MIT License — see [LICENSE](LICENSE). The original [SPOTL Fortran code](https://igppweb.ucsd.edu/~agnew/Spotl/spotlmain.html) is freely available from D. C. Agnew (UCSD). Charlie Sievers' MATLAB port is shared here with his permission.
