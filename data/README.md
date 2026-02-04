# Data

This directory contains processed data products for the Riehen ambient noise tomography study.

## Directory Structure

| Directory | Description | Key Files |
|-----------|-------------|-----------|
| [`stations/`](stations/) | Station coordinates and metadata | `stations_all.csv`, `station_map.png` |
| [`ccf/`](ccf/) | Cross-correlation functions | `riehen_ncfs_wCH_normZ_Allstack_pws_ZZ.npz` |
| [`dispersion-curves/`](dispersion-curves/) | Rayleigh wave dispersion picks | `all_picks_ZZ_lamb1.5_mul2.*` |
| [`vg-maps/`](vg-maps/) | Group velocity maps | `data_picked_all_data_LC0.3_sigma8_ZZ.mat` |
| [`vs-model/`](vs-model/) | 3D shear wave velocity model | `combined_result.mat`, `Vs_sol_mat_*.xyzv` |

## Processing Pipeline

```
stations/          Input station coordinates
    │
    ▼
  ccf/             Cross-correlation of ambient noise
    │
    ▼
dispersion-curves/ FTAN dispersion curve extraction
    │
    ▼
vg-maps/           2D tomographic inversion (Tarantola-Valette)
    │
    ▼
vs-model/          Vs depth inversion (Neighbourhood Algorithm)
```

## Data Summary

| Dataset | Records | Grid | Format |
|---------|---------|------|--------|
| Stations | 230 (198 RI + 32 CH) | - | CSV |
| CCF | 25,651 pairs | - | NPZ |
| Dispersion picks | 406,374 | - | CSV, PKL, MAT |
| Vg maps | 49 periods | 107×102 | MAT |
| Vs model | 501 depths | 107×102×501 | MAT, XYZV |

## Coordinate Reference Systems

| CRS | EPSG | Usage |
|-----|------|-------|
| WGS84 | 4326 | Station coordinates |
| CH1903+/LV95 | 2056 | Swiss national grid, Vs export |
| WGS84/UTM 32N | 32632 | Vs export |
| Local Cartesian | - | Vg maps, Vs inversion |

## File Formats

- **CSV**: Tabular data (stations, dispersion picks)
- **NPZ**: NumPy compressed archive (cross-correlations)
- **MAT**: MATLAB format (velocity maps, models)
- **PKL**: Python pickle (dispersion picks)
- **XYZV**: Tab-separated 3D point cloud (Vs model export)

See individual directory READMEs for detailed field descriptions and usage examples.
