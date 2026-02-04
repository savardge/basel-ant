# Cross-Correlation Processing (ccf-processing)

This directory contains Python scripts for ambient noise cross-correlation processing, based on [NoisePy](https://github.com/noisepy/NoisePy).

## Attribution

### Original NoisePy Authors
- **Chengxin Jiang** (Harvard University)
- **Marine Denolle** (Harvard University / University of Washington)

**Citation:**
> Jiang, C. and Denolle, M. (2020). NoisePy: a new high-performance python tool for seismic ambient noise seismology. *Seismological Research Letters*, 91(3), 1853-1866. https://doi.org/10.1785/0220190364

**License:** MIT (2019)

### Modifications
Modified and extended by Genevieve Savard (2021-2023):
- Reorganized `noise_module.py` into separate modules in `noisepy/`
- Added 3-component normalization functions
- Added S3 dispersion curve picking script with topology-based method
- Added new modules: `binstack.py`, `export2matlab.py`

## Processing Pipeline

```
Raw SAC/miniSEED
      │
      ▼
[S0B] Preprocessing ──────────► ASDF files (time chunks)
      │
      ▼
[S1] FFT & Cross-Correlation ─► CCF ASDF files (station pairs × time)
      │
      ▼
[S2] Stacking ────────────────► Stacked CCF ASDF files
      │
      ▼
[S3] Dispersion Picking ──────► CSV files (period, velocity, SNR, ...)
```

## Main Scripts

| Script | Description |
|--------|-------------|
| `S0B_to_ASDF.py` | Preprocess raw data: detrend, filter, remove response, resample, convert to ASDF |
| `S1_fft_cc_MPI_normZ.py` | Compute cross-correlations with MPI parallelization and 3-component normalization |
| `S2_stacking.py` | Stack CCFs using multiple methods (linear, PWS, robust, nroot, adaptive) |
| `S3_dispersion_curves_autopicking_V3.py` | Extract dispersion curves using FTAN with topology-based picking |

## noisepy/ Module

Functions reorganized from the original NoisePy `noise_module.py`:

| Module | Origin | Description |
|--------|--------|-------------|
| `cross_correlation.py` | NoisePy + new | CCF computation, normalization, whitening. **New:** 2/3-component normalization |
| `stacking.py` | NoisePy | Stacking methods: linear, PWS, robust, adaptive, nroot, selective |
| `preprocess_h5.py` | NoisePy | Data preprocessing and ASDF conversion |
| `dispersion.py` | NoisePy + new | FTAN dispersion extraction. **New:** topology picking, COI filtering, SNR |
| `filter.py` | ObsPy (modified) | Bandpass/lowpass/highpass with bug fix for 2D arrays |
| `plotting.py` | NoisePy (modified) | Visualization functions |
| `binstack.py` | New | Distance binning and FK analysis |
| `export2matlab.py` | New | Export to MATLAB format for tomographic inversion |
| `utils.py` | New | Utility functions (PSD plotting) |

## Key Parameters

Configuration via YAML files in `parameter_files/`:

| Parameter | Typical Value | Description |
|-----------|---------------|-------------|
| `samp_freq` | 25 Hz | Target sampling rate |
| `cc_len` | 1800 s | FFT window length (30 min) |
| `step` | 450 s | Window overlap (75%) |
| `maxlag` | 180 s | Maximum cross-correlation lag |
| `freq_norm` | 'rma' | Frequency normalization (running-mean average) |
| `stack_method` | 'all' | Compute all stacking methods |

## Usage

```bash
# Step 0B: Preprocess raw data
mpirun -n 4 python S0B_to_ASDF.py parameter_files/S0B_params.yaml

# Step 1: Cross-correlation
mpirun -n 4 python S1_fft_cc_MPI_normZ.py parameter_files/S1_params.yaml

# Step 2: Stacking
mpirun -n 4 python S2_stacking.py parameter_files/S2_params.yaml

# Step 3: Dispersion picking (per station pair)
python S3_dispersion_curves_autopicking_V3.py /path/to/stacked_file.h5
```

## Dependencies

- numpy, scipy, pandas
- obspy
- pyasdf
- pycwt
- mpi4py
- numba
- findpeaks (for topology-based picking)
- matplotlib

## References

- Jiang, C. and Denolle, M. (2020). NoisePy: a new high-performance python tool for seismic ambient noise seismology. *Seismological Research Letters*, 91(3), 1853-1866.
- Schimmel, M. and Paulssen, H. (1997). Noise reduction and detection of weak, coherent signals through phase-weighted stacks. *Geophysical Journal International*, 130(2), 497-505.
- Nakata, N. et al. (2015). Body wave extraction and tomography at Long Beach, California, with ambient-noise interferometry. *Journal of Geophysical Research*, 120(2), 1159-1173.
