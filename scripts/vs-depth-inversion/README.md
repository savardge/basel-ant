# Vs Depth Inversion

These scripts perform the depth inversion step, converting a collection of group velocity (Vg) maps into a 3D shear-wave velocity (Vs) model. At each 2D grid cell position, the effective dispersion curve (derived from Vg maps) is inverted using the Neighborhood Algorithm (Sambridge, 1999).

## Method

The inversion uses the Neighborhood Algorithm (NA), a derivative-free global optimization method well-suited for non-linear geophysical inverse problems. The NA iteratively samples parameter space by:

1. Generating an initial ensemble of models randomly distributed across the parameter space
2. Evaluating the misfit of each model against observed dispersion data
3. Resampling preferentially within Voronoi cells surrounding the best-fitting models
4. Repeating until convergence or a maximum number of iterations

The implementation follows the application to ambient-noise tomography in the Geneva Basin by Planès et al. (2020).

## Workflow

### Step 1: Setup gpdc parameters
Run `setup_gpdc_parameters.m` once to determine the output format from gpdc for your desired period bounds. This creates a parameter file in `inputs/`.

### Step 2: Prepare input data
Extract Vg maps and calculate local dispersion curves at each 2D grid cell position. (External step, see parent directory.)

### Step 3: Launch inversion
Use `launch_inversion.m` to run the Vs inversions. Each grid cell is inverted independently, making this well-suited for parallel execution on HPC clusters via SLURM array jobs.

### Step 4: Extract and merge results
Collect inversion outputs and merge them into a format suitable for plotting. (External step.)

### Step 5: Visualize
Plot the results using custom visualization scripts.

## File Structure

```
vs-depth-inversion/
├── README.md                       # This file
│
├── inversion_main.m                # Core Monte Carlo inversion algorithm
├── launch_inversion.m              # Job launcher for cluster execution
├── setup_gpdc_parameters.m         # One-time gpdc parameter setup
│
├── gener_ini_models_walk.m         # Generate initial model ensemble
├── check_constraint_voronoi.m      # Enforce layer constraints
├── resamp_voronoi_constrained.m    # Voronoi cell resampling
├── make_model_file.m               # Write models for gpdc
├── read_disp_data.m                # Parse gpdc output
│
└── inputs/
    └── params_gpdc_T0.5-4.0s.mat   # gpdc output format parameters
```

## References

### Neighborhood Algorithm

Sambridge, M. (1999). Geophysical inversion with a neighbourhood algorithm—I. Searching a parameter space. *Geophysical Journal International*, 138(2), 479-494. https://doi.org/10.1046/j.1365-246X.1999.00876.x

Sambridge, M. (1999). Geophysical inversion with a neighbourhood algorithm—II. Appraising the ensemble. *Geophysical Journal International*, 138(3), 727-746. https://doi.org/10.1046/j.1365-246x.1999.00900.x

### Application to Geneva Basin

Planès, T., Obermann, A., Antunes, V., & Lupi, M. (2020). Ambient-noise tomography of the Greater Geneva Basin in a geothermal exploration context. *Geophysical Journal International*, 220(1), 370-383. https://doi.org/10.1093/gji/ggz458

## Authors

- Thomas Planès (2019) - original implementation
- Genevieve Savard (2021-2023) - modifications and extensions
