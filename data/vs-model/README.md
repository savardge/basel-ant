# Shear Wave Velocity (Vs) Model

This directory contains the 3D shear wave velocity model derived from inversion of group velocity dispersion curves using the Neighbourhood Algorithm.

## Files

| File | Size | Description |
|------|------|-------------|
| `combined_result.mat` | 77.6 MB | Combined inversion results (MATLAB format) |
| `Vs_sol_mat_LV95_elevation.xyzv` | 80.0 MB | 3D Vs model in Swiss LV95 coordinates |
| `Vs_sol_mat_UTM.xyzv` | 47.0 MB | 3D Vs model in UTM Zone 32N coordinates |
| `profiles_near_well/` | - | Full inversion output at selected well locations |

## Inversion Method

Vs depth profiles were computed using the Neighbourhood Algorithm (Sambridge, 1999), implemented in `scripts/vs-depth-inversion/`. At each grid cell, the local dispersion curve (extracted from group velocity maps) is inverted independently to obtain a 1D Vs profile.

### Inversion Parameters

| Parameter | Value | Description |
|-----------|-------|-------------|
| N_ini | 30,000 | Initial random models |
| N_iter | 100 | Number of iterations |
| N_best | 100 | Best models selected per iteration |
| N_resamp_cell | 10 | Voronoi cells for resampling |
| Total models | 130,000 | Models sampled per grid cell |

### Model Parameterization

| Layer | Depth Range (m) | Vs Range (m/s) |
|-------|-----------------|----------------|
| 1 | 50 - 200 | 500 - 4000 |
| 2 | 200 - 400 | 500 - 4000 |
| 3 | 400 - 600 | 500 - 4000 |
| 4 | 600 - 800 | 500 - 4000 |
| 5 | 800 - 1000 | 500 - 4000 |
| 6 | 1000 - 1500 | 500 - 4000 |
| 7 | 1500 - 2000 | 1000 - 4000 |
| 8 | 2000 - 3000 | 1000 - 4000 |
| 9 | 3000 - 5000 | 1000 - 4500 |

## Grid Specification

| Parameter | Value |
|-----------|-------|
| Grid dimensions | 107 × 102 × 501 |
| Horizontal spacing | 200 m |
| Depth range | 5 - 5005 m |
| Depth spacing | 10 m |
| X extent | 0.1 - 21.3 km (local) |
| Y extent | 0.1 - 20.3 km (local) |

## Data Summary

| Parameter | Value |
|-----------|-------|
| Vs range | 985 - 4500 m/s |
| Vg range | 936 - 2232 m/s |
| Period range | 0.51 - 3.89 s |
| Number of periods | 83 |
| NoData value | -9999 |

## File: `combined_result.mat`

| Field | Shape | Units | Description |
|-------|-------|-------|-------------|
| `Vs_sol_mat` | (107, 102, 501) | m/s | Best-fit Vs model |
| `Vs_min_mat` | (107, 102, 501) | m/s | Minimum misfit Vs model |
| `Vs_sol_mat_std` | (107, 102, 501) | m/s | Standard deviation of Vs |
| `vg_sol_mat` | (107, 102, 83) | m/s | Predicted group velocity |
| `vg_min_mat` | (107, 102, 83) | m/s | Group velocity from minimum misfit model |
| `x_profile` | (1, 107) | km | X coordinates (local) |
| `y_profile` | (1, 102) | km | Y coordinates (local) |
| `z_grid_eff` | (1, 501) | m | Depth vector |
| `T_pick_interp` | (1, 83) | s | Interpolated period vector |

## XYZV Files

Tab-separated text files for 3D visualization software.

### `Vs_sol_mat_LV95_elevation.xyzv`

| Column | Units | Description |
|--------|-------|-------------|
| X_LV95 | m | Swiss LV95 Easting (EPSG:2056) |
| Y_LV95 | m | Swiss LV95 Northing |
| Depth_m | m | Depth below surface |
| Vs_mps | m/s | Shear wave velocity (-9999 = NoData) |
| Latitude | ° | WGS84 latitude |
| Longitude | ° | WGS84 longitude |
| Elevation_surface | m | Surface elevation (DEM) |
| Elevation_node | m | Node elevation (surface - depth) |

### `Vs_sol_mat_UTM.xyzv`

| Column | Units | Description |
|--------|-------|-------------|
| X | m | UTM Zone 32N Easting (EPSG:32632) |
| Y | m | UTM Zone 32N Northing |
| Depth_m | m | Depth below surface |
| Vs_mps | m/s | Shear wave velocity (-9999 = NoData) |

## Directory: `profiles_near_well/`

Full inversion output at grid cells near geothermal wells for validation.

| File | Well | Description |
|------|------|-------------|
| `output_ind_lin_5807_OTT2.mat` | Otterbach 2 | Full NA output |
| `output_ind_lin_6232_BAS1.mat` | Basel 1 | Full NA output |
| `output_ind_lin_6359_RIE1.mat` | Riehen 1 | Full NA output |
| `output_ind_lin_6683_RIE2.mat` | Riehen 2 | Full NA output |

### Profile File Fields

| Field | Shape | Description |
|-------|-------|-------------|
| `P_merge` | (130000, 19) | All sampled models (depth-velocity pairs) |
| `misfit_merge` | (130000, 1) | Misfit for each model |
| `disp_mat_merge` | (130000, 83) | Predicted dispersion for each model |
| `vg_pick` | (54, 1) | Observed group velocity picks |
| `T_pick` | (54, 1) | Period of picks |
| `Z_range_mat` | (10, 2) | Depth bounds per layer |
| `V_range_mat` | (10, 2) | Velocity bounds per layer |

## Usage Example (Python)

```python
import scipy.io as sio
import numpy as np
import matplotlib.pyplot as plt

# Load combined results
data = sio.loadmat('combined_result.mat')

# Extract data
Vs = data['Vs_sol_mat']  # Shape: (107, 102, 501)
x = data['x_profile'].flatten()  # km
y = data['y_profile'].flatten()  # km
z = data['z_grid_eff'].flatten()  # m

# Plot horizontal slice at 500 m depth
idx_z = np.argmin(np.abs(z - 500))
Vs_slice = Vs[:, :, idx_z]
Vs_slice[Vs_slice < 0] = np.nan  # Mask NoData

plt.figure(figsize=(10, 8))
plt.pcolormesh(x, y, Vs_slice.T, cmap='jet', shading='auto')
plt.colorbar(label='Vs (m/s)')
plt.xlabel('X (km)')
plt.ylabel('Y (km)')
plt.title(f'Vs at {z[idx_z]} m depth')
plt.axis('equal')
plt.show()
```

## Usage Example (MATLAB)

```matlab
% Load combined results
load('combined_result.mat')

% Plot horizontal slice at 500 m depth
[~, idx_z] = min(abs(z_grid_eff - 500));
Vs_slice = squeeze(Vs_sol_mat(:, :, idx_z));
Vs_slice(Vs_slice < 0) = NaN;

figure;
pcolor(x_profile, y_profile, Vs_slice');
shading flat; colorbar;
xlabel('X (km)'); ylabel('Y (km)');
title(sprintf('Vs at %d m depth', z_grid_eff(idx_z)));
axis equal;
```

## Processing Pipeline

1. **Input**: Group velocity maps from `data/vg-maps/`
2. **Extract local dispersion**: Get Vg(T) at each grid cell
3. **Forward modeling**: Compute theoretical dispersion using gpdc
4. **Inversion**: Neighbourhood Algorithm search for best-fit Vs profile
5. **Output**: 3D Vs model and uncertainty estimates

See `scripts/vs-depth-inversion/README.md` for detailed processing steps.
