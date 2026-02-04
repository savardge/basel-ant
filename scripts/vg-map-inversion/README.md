# Group Velocity Map Inversion (vg-map-inversion)

2D group velocity tomographic inversion using the Tarantola-Valette (1982) iterative least-squares approach.

## Attribution

Originally written by Thomas Planès (2019)
Modified by Genevieve Savard (2021-2023)

## Processing Workflow

```
Dispersion picks (from ccf-processing)
         │
         ▼
[1] format_picks_for_inversion.m
    Format picks into travel times and load G matrix
         │
         ▼
[2] run_inversion_tarantola_valette.m
    Iterative least-squares inversion (3 iterations with outlier downweighting)
         │
         ▼
[3] plot_group_velocity_maps.m  (optional)
    Visualize results
         │
         ▼
[4] gather_velocity_maps.m
    Combine all periods into single output file
         │
         ▼
Output: all_data_LC*_sigma*_[comp].mat → vs-depth-inversion
```

## Scripts

| Script | Description |
|--------|-------------|
| `format_picks_for_inversion.m` | Format dispersion picks into data+kernel files for each period |
| `run_inversion_tarantola_valette.m` | Run iterative inversion for a single period (use with SLURM array) |
| `plot_group_velocity_maps.m` | Visualize group velocity maps (optional) |
| `gather_velocity_maps.m` | Combine all periods into single output file |
| `make_kernel_ray_lines.m` | Build ray path kernel matrix (run once per grid) |

## Input Files

Located in `inputs/` subdirectory:

| File | Size | Description |
|------|------|-------------|
| `riehen-grid-corners.csv` | 322 B | Grid corner coordinates |
| `dist_stat.mat` | 409 KB | Station distances |
| `stat_grid.mat` | 203 KB | Station and grid coordinates |
| `kernel.mat` | 2.0 GB | Pre-computed ray path matrix |
| `map_matrix_terrain_wFaults.mat` | 1.2 MB | Terrain background for plotting |

## Inversion Parameters

| Parameter | Description |
|-----------|-------------|
| `sigma` | Trade-off parameter (controls regularization strength) |
| `LC` | Correlation length [km] (controls smoothness) |
| `rel_err` | Relative error on travel time data (default: 5%) |

## Usage

1. **Configure paths** in each script (datadir, comp, etc.)

2. **Format picks** for all periods:
   ```matlab
   format_picks_for_inversion
   ```

3. **Run inversion** for each period (can parallelize with SLURM):
   ```matlab
   run_inversion_tarantola_valette(1.0)  % for T = 1.0 s
   ```

4. **Gather results** into single file:
   ```matlab
   gather_velocity_maps('../../data-riehen', 'ZZ', 8, 0.3, 0.2:0.1:5.0)
   ```

## References

Tarantola, A. and Valette, B. (1982). Generalized nonlinear inverse problems solved using the least squares criterion. *Reviews of Geophysics*, 20(2), 219-232.

Planès, T., Obermann, A., Antunes, V., & Lupi, M. (2020). Ambient-noise tomography of the Greater Geneva Basin in a geothermal exploration context. *Geophysical Journal International*, 220(1), 370-383. https://doi.org/10.1093/gji/ggz458
