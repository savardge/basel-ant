# Scripts

Processing and analysis scripts for the Riehen ambient noise tomography study.

## Processing Pipeline

```
ccf-processing/          Cross-correlation and dispersion picking (Python/NoisePy)
       │
       ▼
vg-map-inversion/        2D group velocity tomography (MATLAB)
       │
       ▼
vs-depth-inversion/      1D Vs depth inversion (MATLAB)


fracture-Vs-modeling/    Forward modeling for interpretation (MATLAB/Python)
```

## Directory Summaries

### [ccf-processing/](ccf-processing/)
**Language:** Python (NoisePy-based)

Ambient noise cross-correlation processing: raw data preprocessing, FFT-based cross-correlation with MPI parallelization, stacking (linear, PWS, robust), and FTAN dispersion curve extraction with topology-based autopicking.

*Original code: Jiang & Denolle (2020), modified by G. Savard (2021-2023)*

### [vg-map-inversion/](vg-map-inversion/)
**Language:** MATLAB

2D group velocity map inversion using the iterative least-squares method of Tarantola & Valette (1982). Converts dispersion picks into group velocity maps at each period.

*Original code: T. Planès (2019), modified by G. Savard (2021-2023)*

### [vs-depth-inversion/](vs-depth-inversion/)
**Language:** MATLAB

1D shear-wave velocity depth inversion using the Neighborhood Algorithm (Sambridge, 1999). Inverts local dispersion curves at each grid cell into Vs(z) profiles using Voronoi cell resampling.

*Original code: T. Planès (2019), modified by G. Savard (2021-2023)*

### [fracture-Vs-modeling/](fracture-Vs-modeling/)
**Language:** MATLAB/Python

Forward modeling tool for interpreting Vs observations in fractured crystalline basement. Implements the Guo et al. (2017) framework combining Linear Slip Theory with anisotropic Gassmann fluid substitution.

*Not part of the data processing pipeline.*

## Dependencies

### Python
numpy, scipy, pandas, matplotlib, obspy, pyasdf, mpi4py, pycwt, numba, findpeaks

### MATLAB
Signal Processing Toolbox, Parallel Computing Toolbox, gpdc (Geopsy)

## Key References

- Guo, J. et al. (2017). Effects of fracture intersections on seismic dispersion. *Geophys. Prosp.*, 65, 1264-1276.
- Jiang, C. & Denolle, M. (2020). NoisePy: A new high-performance python tool for ambient noise seismology. *Seismol. Res. Lett.*, 91(3), 1853-1866.
- Planès, T. et al. (2020). Ambient-noise tomography of the Greater Geneva Basin. *Geophys. J. Int.*, 220(1), 370-383.
- Sambridge, M. (1999). Geophysical inversion with a neighbourhood algorithm. *Geophys. J. Int.*, 138, 479-494.
- Tarantola, A. & Valette, B. (1982). Generalized nonlinear inverse problems. *Rev. Geophys.*, 20(2), 219-232.
