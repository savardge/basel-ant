# Dispersion Curve Picks

This directory contains Rayleigh wave group velocity dispersion curve picks extracted from ambient noise cross-correlations using Frequency-Time Analysis (FTAN).

## Files

The same data is provided in three formats:

| File | Format | Size |
|------|--------|------|
| `all_picks_ZZ_lamb1.5_mul2.csv` | CSV (tabular) | 42.8 MB |
| `all_picks_ZZ_lamb1.5_mul2.pkl` | Python pickle (nested dict) | 4.3 MB |
| `all_picks_ZZ_lamb1.5_mul2.mat` | MATLAB | 4.5 MB |

### Filename Components

- `ZZ`: Vertical-to-Vertical component correlation
- `lamb1.5`: Minimum distance criterion of 1.5 wavelengths (d/λ ≥ 1.5)
- `mul2`: Outlier removal using 2 standard deviations (picks outside 2σ of the mean were recursively removed)

## Processing Details

Picks were generated using `scripts/ccf-processing/S3_dispersion_curves_autopicking_V3.py` with the scripts/ccf-processing/noisepy/dispersion.py module.

### FTAN Parameters

| Parameter | Value | Description |
|-----------|-------|-------------|
| `Tmin` | 0.2 s | Minimum period |
| `dT` | 0.1 s | Period increment |
| `vmin` | 0.5 km/s | Minimum velocity |
| `vmax` | 4.0 km/s | Maximum velocity |
| `dvel` | 0.01 km/s | Velocity increment |
| `maxgap` | 20 | Maximum velocity jump (0.2 km/s per 0.1 s) |
| `min_score` | 0.7 | Minimum persistence score (topology method) |
| `gauss_alpha` | 5.0 | Gaussian filter width parameter for SNR |

### Processing Steps

1. Load stacked cross-correlation functions from ASDF files
2. Split into negative, positive, and symmetric lag components
3. Compute FTAN dispersion images using `dispersion.get_disp_image_taper()`
4. Extract dispersion curves using topology-based picking
5. Remove picks inside cone of influence (COI)
6. Calculate signal-to-noise ratios using narrowband Gaussian filters
7. Apply quality filters (d/λ ≥ 1.5)

## Data Summary

- **Total picks**: 406,374
- **Station pairs**: 25,191
- **Unique stations**: ~226
- **Period range**: 0.2 - 13.6 seconds
- **Velocity range**: 0.51 - 3.57 km/s
- **Distance range**: 0.9 - 59.3 km

## CSV Format

The CSV file contains 16 columns:

### Dispersion Data

| Column | Description | Units | Range |
|--------|-------------|-------|-------|
| `inst_period` | Instantaneous period | seconds | 0.2 - 13.6 |
| `group_velocity` | Rayleigh wave group velocity | km/s | 0.51 - 3.57 |

### Quality Metrics

| Column | Description | Units | Range |
|--------|-------------|-------|-------|
| `score` | Topology persistence score | - | 1.0 (all ≥ 0.7 threshold) |
| `snr_nbG` | Narrow-band Gaussian-filtered SNR | - | 5.0 - 2153 |
| `snr_bb` | Broadband SNR | - | 1.8 - 2547 |
| `ratio_d_lambda` | Distance-to-wavelength ratio (d/λ) | - | 1.6 - 269 |

### Station Pair Geometry

| Column | Description | Units | Range |
|--------|-------------|-------|-------|
| `azimuth` | Azimuth from source to receiver | degrees | 0 - 360 |
| `backazimuth` | Back-azimuth from receiver to source | degrees | 0 - 360 |
| `distance` | Inter-station distance | km | 0.9 - 59.3 |

### Metadata

| Column | Description | Values |
|--------|-------------|--------|
| `lag` | Cross-correlation lag type | `sym` (symmetric) |
| `component` | Seismic component | `ZZ` |
| `stack_method` | Stacking method | `pws` (phase-weighted stack) |
| `pick_method` | Dispersion picking algorithm | `topology` |
| `stasrc` | Source station code | e.g., `RI.RHE25` |
| `starcv` | Receiver station code | e.g., `RI.RIE18` |
| `pair` | Station pair identifier | e.g., `RI.RHE25-RI.RIE18` |

## Pickle Format (Python)

Nested dictionary structure:

```python
data[source_station][receiver_station] = numpy.ndarray(shape=(2, n_picks))
```

Where:
- Row 0: Period values (seconds)
- Row 1: Group velocity values (km/s)
- Station names use underscore separator (e.g., `RI_RIE01`)

### Usage Example

```python
import pickle

with open('all_picks_ZZ_lamb1.5_mul2.pkl', 'rb') as f:
    data = pickle.load(f)

# Get dispersion curve for a station pair
periods = data['RI_RIE01']['RI_RIE04'][0, :]  # Row 0: periods
velocities = data['RI_RIE01']['RI_RIE04'][1, :]  # Row 1: velocities

# List all available stations
stations = list(data.keys())
print(f"Number of source stations: {len(stations)}")
```

## CSV Usage Example

```python
import pandas as pd

df = pd.read_csv('all_picks_ZZ_lamb1.5_mul2.csv')

# Filter by station pair
pair_df = df[df['pair'] == 'RI.RHE25-RI.RIE18']

# Get dispersion curve
periods = pair_df['inst_period'].values
velocities = pair_df['group_velocity'].values

# Filter by quality (e.g., high SNR and far-field)
high_quality = df[(df['snr_nbG'] > 20) & (df['ratio_d_lambda'] > 3)]
```

## Quality Control Notes

- Topology-based picking identifies dispersion ridges with persistence score ≥ 0.7
- Picks inside the cone of influence are automatically removed
- Minimum d/λ ratio of ~1.5 ensures far-field approximation validity
- Phase-weighted stacking (`pws`) enhances coherent surface wave signals
