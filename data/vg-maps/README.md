# Group Velocity Maps

This directory contains Rayleigh wave group velocity maps produced by 2D tomographic inversion of the dispersion curve picks.

## File

**`data_picked_all_data_LC0.3_sigma8_ZZ.mat`**

Filename components:
- `LC0.3`: Correlation length = 0.3
- `sigma8`: Regularization parameter σ = 8
- `ZZ`: Vertical-to-Vertical component correlation

## Inversion Method

Group velocity maps were computed using the iterative least-squares inversion approach of Tarantola & Valette (1982), implemented in `scripts/vg-map-inversion/`. The inversion performs up to 3 iterations, downweighting residuals at each step to reduce the influence of outliers.

## Grid Specification

| Parameter | Value |
|-----------|-------|
| Grid dimensions | 107 × 102 cells |
| Grid spacing | 200 m (0.2 km) |
| X extent | 0 - 21.2 km |
| Y extent | 0 - 20.2 km |
| Total grid points | 10,914 |
| Coordinate system | Local Cartesian (km) |

## Data Summary

| Parameter | Value |
|-----------|-------|
| Period range | 0.2 - 5.0 s |
| Period step | 0.1 s |
| Number of periods | 49 |
| Velocity range | 0.93 - 2.73 km/s |
| Maximum ray count | 12,442 rays per cell |

## Data Fields

### Dispersion Curves at Grid Points

| Field | Shape | Units | Description |
|-------|-------|-------|-------------|
| `vg_pick_mat` | (49, 10914) | m/s | Group velocity (chosen second iteration) |
| `vg_pick_mat1` | (49, 10914) | m/s | Group velocity after 1st inversion |
| `vg_pick_mat2` | (49, 10914) | m/s | Group velocity after 2nd inversion |
| `vg_pick_mat3` | (49, 10914) | m/s | Group velocity after 3rd inversion |

### Ray Coverage

| Field | Shape | Units | Description |
|-------|-------|-------|-------------|
| `raycount_all` | (49, 107, 102) | - | Ray count per grid cell per period |
| `raycount_total` | (107, 102) | - | Total ray count per grid cell |

### Grid Definition

| Field | Shape | Units | Description |
|-------|-------|-------|-------------|
| `x_grid` | (1, 107) | km | X coordinates of grid nodes (local spherical transformation) |
| `y_grid` | (1, 102) | km | Y coordinates of grid nodes |
| `dx_grid` | scalar | km | Grid spacing in X (0.2 km) |
| `dy_grid` | scalar | km | Grid spacing in Y (0.2 km) |
| `ind_x_range` | (1, 107) | - | X index range |
| `ind_y_range` | (1, 102) | - | Y index range |
| `T_pick` | (49, 1) | s | Period vector |

### Inversion Parameters

| Field | Shape | Description |
|-------|-------|-------------|
| `LC` | scalar | Correlation length (0.3 km) |
| `sigma` | scalar | Regularization parameter (8) |
| `comp` | string | Component ('ZZ') |
| `data_file` | string | Source data file path |

## Usage Example (Python)

```python
import scipy.io as sio
import numpy as np
import matplotlib.pyplot as plt

# Load data
data = sio.loadmat('data_picked_all_data_LC0.3_sigma8_ZZ.mat')

# Extract grid and velocities
x = data['x_grid'].flatten()  # km
y = data['y_grid'].flatten()  # km
T = data['T_pick'].flatten()  # seconds
Vg = data['vg_pick_mat']  # Shape: (49, 10914), units: m/s

# Reshape velocity to 2D grid for a specific period
idx_T = np.argmin(np.abs(T - 1.0))  # T = 1.0 s
Vg_2d = Vg[idx_T, :].reshape(len(x), len(y))

# Plot
plt.figure(figsize=(10, 8))
plt.pcolormesh(x, y, Vg_2d.T / 1000, cmap='jet_r', shading='auto')
plt.colorbar(label='Group Velocity (km/s)')
plt.xlabel('X (km)')
plt.ylabel('Y (km)')
plt.title(f'Group Velocity at T = {T[idx_T]:.1f} s')
plt.axis('equal')
plt.show()
```

## Usage Example (MATLAB)

```matlab
% Load data
load('data_picked_all_data_LC0.3_sigma8_ZZ.mat')

% Reshape velocity to 2D grid for T = 1.0 s
[~, idx_T] = min(abs(T_pick - 1.0));
Vg_2d = reshape(vg_pick_mat(idx_T, :), length(x_grid), length(y_grid));

% Plot
figure;
pcolor(x_grid, y_grid, Vg_2d' / 1000);
shading flat; colorbar;
xlabel('X (km)'); ylabel('Y (km)');
title(sprintf('Group Velocity at T = %.1f s', T_pick(idx_T)));
axis equal;
```

## Processing Pipeline

1. **Input**: Dispersion curve picks from `data/dispersion-curves/`
2. **Kernel construction**: Ray path matrix linking station pairs to grid cells
3. **Iterative inversion**: Solve for slowness with residual downweighting
4. **Output**: Group velocity maps for 49 periods

See `scripts/vg-map-inversion/README.md` for detailed processing steps.
