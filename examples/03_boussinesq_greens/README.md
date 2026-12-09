# Example 3: Boussinesq Green's Function for Buried Receivers

The standard SPOTL Green's functions (Farrell 1972) describe the tidal load response **at the Earth's surface**. For receivers buried at seismogenic depths (15–35 km), a depth correction is needed.

## The physics

SPOTL: The Remix uses the **Boussinesq (1885) half-space solution** as formulated in Malvern (1969) to compute the near-field strain at depth. The key idea:

A unit pressure load `P` at the surface of an elastic half-space produces stress at a point `(r, z)` given by:

```
T_rr = P/(2πR²) × [−3r²z/R³ + R(1−2ν)/(R+z)]   # radial-radial
T_tt = P(1−2ν)/(2πR²) × [z/R − R/(R+z)]          # tangential-tangential
T_zz = −3P z³ / (2π R⁵)                           # vertical-vertical
T_rz = −3P r z² / (2π R⁵)                         # radial-vertical shear
```

where `R = √(r² + z²)` and `r = 111,325 × Δ` (surface distance from load in meters).

Strain follows from Hooke's law, then SPOTL's standard ring-area and log-integral normalisation is applied.

## Near-field vs. far-field

The Boussinesq approximation is only valid for a **flat half-space** — at large distances (Δ > 10°) the spherical Earth corrections become significant. SPOTL therefore:

- **Near-field (Δ < 10°, 188 grid points)**: replaces ETT/ELL with Boussinesq `e_rr`/`e_tt`; adds `e_zz` and `e_rz` as new columns
- **Far-field (Δ ≥ 10°)**: ETT/ELL and depth strains set to **zero**

The displacement, gravity, tilt and potential columns (from the Farrell Green's functions) are kept at all distances since those are well-modelled by spherical Earth theory everywhere.

## Running the demo

```bash
python boussinesq_demo.py
```

This prints each step of the computation and produces `boussinesq_greens.png` showing the four strain components as a function of angular distance.

## References

- Boussinesq, J. (1885). *Application des potentiels...* Gauthier-Villars, Paris.
- Malvern, L. E. (1969). *Introduction to the Mechanics of a Continuous Medium*. Prentice-Hall.
- Farrell, W. E. (1972). Deformation of the Earth by surface loads. *Rev. Geophys.*, 10, 761–797.
- Agnew, D. C. (1997). NLOADF: a program for computing ocean-tide loading. *J. Geophys. Res.*, 102, 5109–5110.
