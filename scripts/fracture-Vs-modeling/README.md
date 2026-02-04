# Documentation: `compute_Vs.m`

## Modeling Shear Wave Velocity in Fractured, Fluid-Saturated Rocks

### Summary 

The frequency-dependent elastic properties of the fractured reservoir were modeled using the theoretical framework of Guo et al. (2017). This approach combines Linear Slip Theory (Schoenberg & Sayers, 1995) with anisotropic Gassmann fluid substitution to compute the effective stiffness tensor of a fluid-saturated porous rock containing two orthogonal sets of intersecting fractures. The model captures three distinct frequency regimes governed by wave-induced fluid flow (WIFF): (1) a low-frequency limit where fluid pressure equilibrates throughout the fracture network and background matrix; (2) an intermediate plateau frequency where fractures communicate hydraulically with each other but remain isolated from the matrix; and (3) a high-frequency limit where all fluid compartments behave as hydraulically isolated. For each regime, the 6×6 stiffness matrix is constructed by first computing the compliance of the dry fractured rock, then applying the appropriate Gassmann saturation scheme. P- and S-wave velocities are subsequently obtained by solving the Christoffel equation for wave propagation at arbitrary angles through the resulting anisotropic medium. This methodology enables the prediction of seismic velocity dispersion and anisotropy as a function of fracture compliance, connectivity, and fluid properties—parameters that are critical for characterizing fractured geothermal and hydrocarbon reservoirs from seismic data.

---

This document provides a detailed, step-by-step explanation of the MATLAB script `compute_Vs.m`, which implements the theoretical framework from **Guo et al. (2017)** - "Effects of fracture intersections on seismic dispersion: theoretical predictions versus numerical simulations" (Geophysical Prospecting, 65, 1264-1276).

---

## Table of Contents

1. [Physical Background](#1-physical-background)
2. [Input Parameters](#2-input-parameters)
3. [Step 1: Compute Auxiliary Parameters](#3-step-1-compute-auxiliary-parameters)
4. [Step 2: Build Compliance and Stiffness Matrices](#4-step-2-build-compliance-and-stiffness-matrices)
5. [Step 3: Low-Frequency Limit (LF)](#5-step-3-low-frequency-limit-lf)
6. [Step 4: Intermediate/Plateau Frequency (PF)](#6-step-4-intermediateplateau-frequency-pf)
7. [Step 5: High-Frequency Limit (HF)](#7-step-5-high-frequency-limit-hf)
8. [Step 6: Wavenumber and Velocity Computation](#8-step-6-wavenumber-and-velocity-computation)
9. [Outputs and Plots](#9-outputs-and-plots)
10. [Summary of Variables](#10-summary-of-variables)

---

## 1. Physical Background

### 1.1 The Problem

When seismic waves propagate through fluid-saturated fractured rocks, they induce pressure gradients that cause fluid to flow. This **wave-induced fluid flow (WIFF)** causes:
- **Velocity dispersion** (velocity depends on frequency)
- **Seismic attenuation** (energy loss)

### 1.2 Three Frequency Regimes

The script models three distinct frequency regimes based on fluid pressure communication:

| Regime | Code Frequency | Physical State |
|--------|---------------|----------------|
| **Low Frequency (LF)** | 10⁻⁶ Hz | Full pressure equilibration: fractures ↔ fractures ↔ background matrix |
| **Plateau Frequency (PF)** | 1 Hz | Partial equilibration: fractures ↔ fractures (isolated from matrix) |
| **High Frequency (HF)** | 10⁶ Hz | No equilibration: all fluid compartments isolated |

### 1.3 Key Concept: Fracture Connectivity

- **Intersecting fractures**: Show all three regimes (LF → PF → HF)
- **Non-intersecting fractures**: Skip the plateau; HF behavior applies even at intermediate frequencies

The **difference between PF and HF** quantifies the effect of fracture connectivity on seismic velocities.

### 1.4 Geometry Assumed

The script assumes:
- Two orthogonal sets of fractures (perpendicular to x and y axes)
- Wave propagation in the x-y plane
- Plane strain condition (infinite extent in z-direction)

```
        y
        ↑
        |  ═══════  (horizontal fractures, normal to y)
        |
        |  ║   ║   (vertical fractures, normal to x)
        |  ║   ║
        └──────────→ x
```

---

## 2. Input Parameters

### 2.1 Rock Physical Properties (Background Matrix)

Parameters from Savard et al. (Table S1) for URG crystalline basement:

```matlab
% Based on E = 65 GPa (Ziegler & Valley 2021) and nu = 0.22 (typical granite)
% mu = E/(2*(1+nu)) = 26.64 GPa
% K = E/(3*(1-2*nu)) = 38.69 GPa
mum_b = 26.64e9;   % Background shear modulus [Pa]
kb_b = 38.69e9;    % Background drained bulk modulus [Pa]
ks_b = 45e9;       % Grain (solid) bulk modulus [Pa]
phi_b = 0.01;      % Background porosity [-]
vol_f = 1e-3;      % Fracture volume fraction [-]
rhos_b = 2.65e3;   % Grain density [kg/m³]
```

| Parameter | Symbol | Description | Value | Units | Source |
|-----------|--------|-------------|-------|-------|--------|
| `E` | E | Young's modulus | 65 GPa | Pa | Ziegler & Valley (2021) |
| `nu` | ν | Poisson's ratio | 0.22 | - | Typical granite |
| `mum_b` | μ_b | Shear modulus (derived from E, ν) | 26.64 GPa | Pa | |
| `kb_b` | K_b | Drained bulk modulus (derived from E, ν) | 38.69 GPa | Pa | |
| `ks_b` | K_s | Bulk modulus of the solid grains | 45 GPa | Pa | Quiroga (2022) |
| `phi_b` | φ_b | Porosity of the background matrix | 0.01 (1%) | - | Typical crystalline basement |
| `vol_f` | φ_f | Fracture volume fraction | 10⁻³ | - | Quiroga (2022) |
| `rhos_b` | ρ_s | Density of solid grains | 2650 kg/m³ | kg/m³ | Quartz-feldspar average |

### 2.2 Fluid Properties

Fluid properties at reservoir conditions (~180°C) estimated using Batzle & Wang (1992):

```matlab
kf_b = 2.3e9;      % Fluid bulk modulus [Pa]
rhof_b = 1.07e3;   % Fluid density [kg/m³]
```

| Parameter | Symbol | Description | Value | Units | Source |
|-----------|--------|-------------|-------|-------|--------|
| `kf_b` | K_f | Bulk modulus of the pore fluid (brine) | 2.3 GPa | Pa | Batzle & Wang (1992) |
| `rhof_b` | ρ_f | Density of the pore fluid | 1070 kg/m³ | kg/m³ | Batzle & Wang (1992) |

### 2.3 Bulk Density Calculation

```matlab
rob_avg = phi_b*rhof_b + (1 - phi_b)*rhos_b;
```

**Equation:**

$$\rho_{bulk} = \phi_b \cdot \rho_f + (1 - \phi_b) \cdot \rho_s$$

This is the volume-weighted average density of the saturated background rock.

---

## 3. Step 1: Compute Auxiliary Parameters

### 3.1 Drained P-wave Modulus

```matlab
L_b = kb_b + 4*mum_b/3;
```

**Equation:**

$$L_b = K_b + \frac{4}{3}\mu_b$$

The P-wave modulus relates stress to strain for a P-wave in a drained (dry) medium.

### 3.2 Biot-Willis Coefficient

```matlab
alfa_b = 1 - kb_b/ks_b;
```

**Equation:**

$$\alpha_b = 1 - \frac{K_b}{K_s}$$

The Biot-Willis coefficient (α) represents the fraction of applied stress that affects the pore fluid. It ranges from φ (for stiff frames) to 1 (for soft frames).

### 3.3 Biot's Pore Space Modulus (kav_b)

```matlab
kav_b = 1./((alfa_b - phi_b)./ks_b + phi_b./kf_b);
```

**Equation:**

$$M_b = \frac{1}{\frac{\alpha_b - \phi_b}{K_s} + \frac{\phi_b}{K_f}}$$

This is the pore space modulus that appears in Gassmann's equations. It quantifies how much fluid pressure builds up for a given volumetric strain.

### 3.4 Undrained P-wave Modulus

```matlab
C_b = L_b + alfa_b.^2.*kav_b;
```

**Equation:**

$$C_b = L_b + \alpha_b^2 M_b$$

The undrained P-wave modulus is higher than the drained modulus because fluid stiffens the rock when it cannot escape.

### 3.5 Saturated Bulk Modulus (Gassmann)

```matlab
kb_b_sat = kb_b + alfa_b^2*kav_b;
```

**Equation (Gassmann):**

$$K_b^{sat} = K_b + \alpha_b^2 M_b$$

This is the famous Gassmann equation for fluid substitution.

### 3.6 Auxiliary Parameter γ

```matlab
gammab = mum_b/L_b;
```

**Equation:**

$$\gamma_b = \frac{\mu_b}{L_b} = \frac{\mu_b}{K_b + \frac{4}{3}\mu_b}$$

### 3.7 Young's Modulus (Dry)

```matlab
Eb = (3 - 4*gammab)/(1 - gammab)*mum_b;
```

**Equation:**

$$E_b = \frac{3 - 4\gamma_b}{1 - \gamma_b} \mu_b$$

This can also be written as:

$$E_b = \frac{9 K_b \mu_b}{3K_b + \mu_b}$$

### 3.8 Poisson's Ratio (Dry)

```matlab
nub = (1/2 - gammab)/(1 - gammab);
```

**Equation:**

$$\nu_b = \frac{\frac{1}{2} - \gamma_b}{1 - \gamma_b}$$

This can also be written as:

$$\nu_b = \frac{3K_b - 2\mu_b}{2(3K_b + \mu_b)}$$

### 3.9 Saturated Poisson's Ratio and Young's Modulus

```matlab
nub_sat = (3*kb_b_sat - 2*mum_b)/2/(3*kb_b_sat + mum_b);
Eb_sat = (9*kb_b_sat*mum_b)/(3*kb_b_sat + mum_b);
```

**Equations:**

$$\nu_b^{sat} = \frac{3K_b^{sat} - 2\mu_b}{2(3K_b^{sat} + \mu_b)}$$

$$E_b^{sat} = \frac{9 K_b^{sat} \mu_b}{3K_b^{sat} + \mu_b}$$

Note: Shear modulus μ_b is unchanged by fluid saturation (Gassmann's result).

---

## 4. Step 2: Build Compliance and Stiffness Matrices

### 4.1 Compliance Matrix of Dry Isotropic Background

```matlab
Sb3d_dry = [1/Eb      -nub/Eb   -nub/Eb   0        0        0;
            -nub/Eb   1/Eb      -nub/Eb   0        0        0;
            -nub/Eb   -nub/Eb   1/Eb      0        0        0;
            0         0         0         1/mum_b  0        0;
            0         0         0         0        1/mum_b  0;
            0         0         0         0        0        1/mum_b];
```

**Matrix Form (Voigt notation):**

$$\mathbf{S}_b^{dry} = \begin{pmatrix}
\frac{1}{E_b} & -\frac{\nu_b}{E_b} & -\frac{\nu_b}{E_b} & 0 & 0 & 0 \\
-\frac{\nu_b}{E_b} & \frac{1}{E_b} & -\frac{\nu_b}{E_b} & 0 & 0 & 0 \\
-\frac{\nu_b}{E_b} & -\frac{\nu_b}{E_b} & \frac{1}{E_b} & 0 & 0 & 0 \\
0 & 0 & 0 & \frac{1}{\mu_b} & 0 & 0 \\
0 & 0 & 0 & 0 & \frac{1}{\mu_b} & 0 \\
0 & 0 & 0 & 0 & 0 & \frac{1}{\mu_b}
\end{pmatrix}$$

This is the standard compliance matrix for an isotropic material in Voigt notation where indices 1,2,3 = normal stresses/strains (xx, yy, zz) and 4,5,6 = shear stresses/strains (yz, xz, xy).

### 4.2 Stiffness Matrix of Saturated Isotropic Background

```matlab
Cb = [C_b        C_b-2*mum_b  C_b-2*mum_b  0      0      0;
      C_b-2*mum_b  C_b        C_b-2*mum_b  0      0      0;
      C_b-2*mum_b  C_b-2*mum_b  C_b        0      0      0;
      0          0          0          mum_b  0      0;
      0          0          0          0      mum_b  0;
      0          0          0          0      0      mum_b];
```

**Matrix Form:**

$$\mathbf{C}_b^{sat} = \begin{pmatrix}
C_b & C_b - 2\mu_b & C_b - 2\mu_b & 0 & 0 & 0 \\
C_b - 2\mu_b & C_b & C_b - 2\mu_b & 0 & 0 & 0 \\
C_b - 2\mu_b & C_b - 2\mu_b & C_b & 0 & 0 & 0 \\
0 & 0 & 0 & \mu_b & 0 & 0 \\
0 & 0 & 0 & 0 & \mu_b & 0 \\
0 & 0 & 0 & 0 & 0 & \mu_b
\end{pmatrix}$$

where:
- Diagonal elements: C₁₁ = C₂₂ = C₃₃ = C_b (undrained P-wave modulus)
- Off-diagonal: C₁₂ = C₁₃ = C₂₃ = C_b - 2μ_b = K_b^sat + (1/3)μ_b
- Shear: C₄₄ = C₅₅ = C₆₆ = μ_b

```matlab
Sb = inv(Cb);  % Compliance matrix of saturated background
```

### 4.3 Fracture Compliance Matrix (Dry Fractures)

```matlab
Z11_dry = 2e-11;    % Normal compliance, fractures ⊥ to x-axis [m/Pa]
Z22_dry = Z11_dry;  % Normal compliance, fractures ⊥ to y-axis [m/Pa]
Z33_dry = 0;        % No fractures ⊥ to z-axis
Z12_dry = 0;        % Coupling terms (zero for orthogonal sets)
Z13_dry = 0;
Z23_dry = 0;
Z44_dry = Z11_dry;  % Shear compliance (yz-plane)
Z55_dry = Z44_dry;  % Shear compliance (xz-plane)
Z66_dry = 2*Z44_dry; % Shear compliance (xy-plane) - sum of both sets
```

**Understanding Fracture Compliance (Z_N and Z_T):**

Fracture compliance quantifies how much a fracture opens (normal) or slides (tangential) under applied stress:

$$\Delta u_n = Z_N \cdot \sigma_n \quad \text{(normal displacement)}$$
$$\Delta u_t = Z_T \cdot \tau \quad \text{(tangential displacement)}$$

| Parameter | Physical Meaning |
|-----------|-----------------|
| Z₁₁ | Normal compliance of vertical fractures (⊥ to x) |
| Z₂₂ | Normal compliance of horizontal fractures (⊥ to y) |
| Z₄₄, Z₅₅ | Shear compliance in planes containing z-axis |
| Z₆₆ | Shear compliance in xy-plane (sum of both fracture sets) |

**The compliance matrix for fractures:**

```matlab
Sf3d_dry_frac = [Z11_dry  Z12_dry  Z13_dry  0        0        0;
                 Z12_dry  Z22_dry  Z23_dry  0        0        0;
                 Z13_dry  Z23_dry  Z33_dry  0        0        0;
                 0        0        0        Z44_dry  0        0;
                 0        0        0        0        Z55_dry  0;
                 0        0        0        0        0        Z66_dry];
```

**Note on compliance values:**
- Z = 2×10⁻¹¹ m/Pa corresponds to fractures ~10-100 m long
- Larger fractures → higher compliance → stronger effect on Vs
- This is **THE key parameter** to vary for sensitivity analysis

---

## 5. Step 3: Low-Frequency Limit (LF)

At low frequencies, fluid has time to equilibrate everywhere: between fractures and between fractures and background matrix.

### 5.1 Linear Slip Theory: Dry Fractured Rock

```matlab
S3d_LST_dry = Sb3d_dry + Sf3d_dry_frac;
C3d_LST_dry = inv(S3d_LST_dry);
```

**Linear Slip Theory (Schoenberg & Sayers, 1995):**

$$\mathbf{S}^{dry}_{total} = \mathbf{S}_b^{dry} + \mathbf{S}_f^{dry}$$

The compliance of a fractured rock equals the background compliance plus the excess compliance from fractures.

### 5.2 Anisotropic Gassmann: Saturate the Entire Medium

**Step 1: Compute anisotropic Biot-Willis coefficients**

```matlab
alfa1_gas_LST = 1 - (C3d_LST_dry(1,1) + C3d_LST_dry(1,2) + C3d_LST_dry(1,3))/3/ks_b;
alfa2_gas_LST = 1 - (C3d_LST_dry(2,1) + C3d_LST_dry(2,2) + C3d_LST_dry(2,3))/3/ks_b;
alfa3_gas_LST = 1 - (C3d_LST_dry(3,1) + C3d_LST_dry(3,2) + C3d_LST_dry(3,3))/3/ks_b;
```

**Equation (Guo et al., Eq. 20):**

$$\alpha_m = 1 - \frac{\sum_{n=1}^{3} C_{mn}^{dry}}{3 K_s}, \quad m = 1, 2, 3$$

**Step 2: Compute generalized bulk modulus**

```matlab
k_star_gas_LST = 1/9*sum(sum(C3d_LST_dry(1:3,1:3)));
```

$$K^* = \frac{1}{9} \sum_{i=1}^{3} \sum_{j=1}^{3} C_{ij}^{dry}$$

**Step 3: Compute pore space modulus**

```matlab
M_gas_LST = ks_b/((1 - k_star_gas_LST/ks_b) - (phi_b + vol_f)*(1 - ks_b/kf_b));
```

$$M = \frac{K_s}{(1 - K^*/K_s) - \phi_{total}(1 - K_s/K_f)}$$

where φ_total = φ_b + φ_f (background + fracture porosity)

**Step 4: Apply anisotropic Gassmann**

```matlab
for ig = 1:6
    for jg = 1:6
        cb3d_gas_LST_3D(ig,jg) = C3d_LST_dry(ig,jg) + alfa_gas_LST(ig)*alfa_gas_LST(jg)*M_gas_LST;
    end
end
```

**Anisotropic Gassmann Equation (Gassmann 1951; Gurevich 2003):**

$$C_{ij}^{sat} = C_{ij}^{dry} + \alpha_i \alpha_j M$$

This gives the **low-frequency saturated stiffness matrix** `cb3d_gas_LST_3D`.

---

## 6. Step 4: Intermediate/Plateau Frequency (PF)

At intermediate frequencies:
- Fractures **communicate with each other** (pressure equilibrates between connected fractures)
- Fractures are **isolated from background matrix** (no flow into/out of matrix pores)

This regime only exists for **intersecting fractures**.

### 6.1 Start with Saturated Background + Dry Fractures

```matlab
S3d_LST_dry1 = Sb + Sf3d_dry_frac;  % Note: Sb is saturated background
C3d_LST_dry1 = inv(S3d_LST_dry1);
```

Here we use `Sb` (saturated background compliance) instead of `Sb3d_dry` (dry background).

### 6.2 Apply Gassmann to Saturate Only the Fractures

```matlab
alfa1_gas_LST = 1 - (C3d_LST_dry1(1,1) + C3d_LST_dry1(1,2) + C3d_LST_dry1(1,3))/3/kb_b_sat;
% ... similar for alfa2, alfa3
```

**Key difference from LF:** The reference modulus is now K_b^sat (saturated background bulk modulus) instead of K_s (grain modulus).

```matlab
k_star_gas_LST = 1/9*sum(sum(C3d_LST_dry1(1:3,1:3)));
M_gas_LST = kb_b_sat/((1 - k_star_gas_LST/kb_b_sat) - vol_f*(1 - kb_b_sat/kf_b));
```

**Modified pore space modulus:**

$$M_1 = \frac{K_b^{sat}}{(1 - K_1^*/K_b^{sat}) - \phi_f(1 - K_b^{sat}/K_f)}$$

Note: Only fracture porosity φ_f appears (not total porosity), because background is already saturated.

```matlab
for ig = 1:6
    for jg = 1:6
        c3d_PF_LST(ig,jg) = C3d_LST_dry1(ig,jg) + alfa_gas_LST(ig)*alfa_gas_LST(jg)*M_gas_LST;
    end
end
```

This gives the **plateau frequency stiffness matrix** `c3d_PF_LST`.

---

## 7. Step 5: High-Frequency Limit (HF)

At high frequencies:
- **No fluid communication** anywhere
- Each fracture behaves as if isolated
- Fluid stiffens individual fractures

### 7.1 Compute Saturated Fracture Compliance

**Guo et al. (2017), Equations 33-36:**

```matlab
deltan1 = C_b * Z11_dry / (1 + C_b * Z11_dry);
Z11_sat = Z11_dry / (1 + kf_b*deltan1/(C_b*vol_f*(1-deltan1)) * (1/(1 - kf_b/kb_b_sat)));
```

**Equations:**

$$\Delta_{N1} = \frac{C_b \cdot Z_{N1}^{dry}}{1 + C_b \cdot Z_{N1}^{dry}}$$

$$Z_{N1}^{sat} = \frac{Z_{N1}^{dry}}{1 + \frac{K_f \Delta_{N1}}{C_b \phi_f (1 - \Delta_{N1})} \cdot \frac{1}{1 - K_f/K_b^{sat}}}$$

**Physical interpretation:**
- Δ_N is a dimensionless weakness parameter
- Fluid in isolated fractures provides additional stiffness
- Z^sat < Z^dry (saturated compliance is lower = stiffer)

**Shear compliance is unchanged:**

```matlab
Z44_sat = Z44_dry;
Z55_sat = Z55_dry;
Z66_sat = Z66_dry;
```

Shear compliance is unaffected by fluid (fluids don't resist shear).

### 7.2 Build HF Stiffness Matrix

```matlab
Sf3d_sat_frac = [Z11_sat  Z12_sat  Z13_sat  0        0        0;
                 Z12_sat  Z22_sat  Z23_sat  0        0        0;
                 Z13_sat  Z23_sat  Z33_sat  0        0        0;
                 0        0        0        Z44_sat  0        0;
                 0        0        0        0        Z55_sat  0;
                 0        0        0        0        0        Z66_sat];

S3d_LST_sat = Sb + Sf3d_sat_frac;
c3d_HF_LST = inv(S3d_LST_sat);
```

This gives the **high-frequency stiffness matrix** `c3d_HF_LST`.

---

## 8. Step 6: Wavenumber and Velocity Computation

### 8.1 Extract Stiffness Coefficients at Three Frequencies

```matlab
frec_vec = [1e-6 1 1e6];  % Representative frequencies [Hz]

C11 = [cb3d_gas_LST_3D(1,1)  c3d_PF_LST(1,1)  c3d_HF_LST(1,1)];
C12 = [cb3d_gas_LST_3D(1,2)  c3d_PF_LST(1,2)  c3d_HF_LST(1,2)];
C22 = [cb3d_gas_LST_3D(2,2)  c3d_PF_LST(2,2)  c3d_HF_LST(2,2)];
C66 = [cb3d_gas_LST_3D(6,6)  c3d_PF_LST(6,6)  c3d_HF_LST(6,6)];
C16 = [cb3d_gas_LST_3D(1,6)  c3d_PF_LST(1,6)  c3d_HF_LST(1,6)];
C26 = [cb3d_gas_LST_3D(2,6)  c3d_PF_LST(2,6)  c3d_HF_LST(2,6)];
```

### 8.2 Incidence Angles

```matlab
theta_vec = [0 45 90]*pi/180;
```

- **0°**: Wave propagating along x-axis
- **45°**: Wave propagating at 45° in x-y plane (relevant for conjugate fractures at ±45°)
- **90°**: Wave propagating along y-axis

### 8.3 Christoffel Equation for Anisotropic Media

For each frequency and angle, the script solves for wavenumbers:

```matlab
P = C11(ifrec)*sin(theta1)^2 + 2*C16(ifrec)*sin(theta1)*cos(theta1) + C66(ifrec)*cos(theta1)^2;
Q = 2*C26(ifrec)*sin(theta1)*cos(theta1) + C66(ifrec)*sin(theta1)^2 + C22(ifrec)*cos(theta1)^2;
R = (C12(ifrec)+C66(ifrec))*sin(theta1)*cos(theta1) + C16(ifrec)*sin(theta1)^2 + C26(ifrec)*cos(theta1)^2;
```

**Christoffel equation coefficients for 2D propagation:**

$$P = C_{11}\sin^2\theta + 2C_{16}\sin\theta\cos\theta + C_{66}\cos^2\theta$$
$$Q = 2C_{26}\sin\theta\cos\theta + C_{66}\sin^2\theta + C_{22}\cos^2\theta$$
$$R = (C_{12}+C_{66})\sin\theta\cos\theta + C_{16}\sin^2\theta + C_{26}\cos^2\theta$$

### 8.4 Solve the Quartic Equation

```matlab
ec1 = (P*Q - R^2);
ec2 = -omega^2*rob_avg*(P + Q);
ec3 = omega^4*rob_avg^2;

ecuacion = [ec1 0 ec2 0 ec3];
k = roots(ecuacion);
```

**Dispersion relation (quartic in k):**

$$(PQ - R^2)k^4 - \omega^2\rho(P + Q)k^2 + \omega^4\rho^2 = 0$$

This is a biquadratic equation; solutions come in ±pairs for P and S waves.

### 8.5 Extract Velocities

```matlab
v_fis_pos = omega./real(k_fis_pos);  % Phase velocity
```

**Phase velocity:**

$$V = \frac{\omega}{\text{Re}(k)}$$

The script identifies P-wave (faster) and S-wave (slower) from the solutions.

---

## 9. Outputs and Plots

### 9.1 Figure 31: Stiffness Coefficients vs Frequency

```matlab
semilogx(frec_vec, real(C11), '*b', frec_vec, real(C12), 'g', ...
         frec_vec, real(C22), 'r', frec_vec, real(C66), 'm');
```

Shows how C₁₁, C₁₂, C₂₂, C₆₆ change across the three frequency regimes.

### 9.2 Figure 32: Velocities at 45° Incidence

```matlab
subplot 121
semilogx(frec_vec, v_sv_anis(2,:), '-*b');  % Vs at 45°

subplot 122
semilogx(frec_vec, v_p_anis(2,:), '-*b');   % Vp at 45°
```

Shows Vs and Vp at 45° incidence angle (index 2 in theta_vec).

---

## 10. Summary of Variables

### Input Parameters

| Variable | Symbol | Description | Units |
|----------|--------|-------------|-------|
| `mum_b` | μ_b | Background shear modulus | Pa |
| `kb_b` | K_b | Background drained bulk modulus | Pa |
| `ks_b` | K_s | Grain bulk modulus | Pa |
| `phi_b` | φ_b | Background porosity | - |
| `vol_f` | φ_f | Fracture volume fraction | - |
| `rhos_b` | ρ_s | Grain density | kg/m³ |
| `kf_b` | K_f | Fluid bulk modulus | Pa |
| `rhof_b` | ρ_f | Fluid density | kg/m³ |
| `Z11_dry` | Z_N | Normal fracture compliance | m/Pa |
| `Z44_dry` | Z_T | Tangential fracture compliance | m/Pa |

### Computed Quantities

| Variable | Symbol | Description | Units |
|----------|--------|-------------|-------|
| `rob_avg` | ρ_bulk | Bulk density | kg/m³ |
| `L_b` | L_b | Drained P-wave modulus | Pa |
| `alfa_b` | α | Biot-Willis coefficient | - |
| `kav_b` | M | Pore space modulus | Pa |
| `C_b` | C_b | Undrained P-wave modulus | Pa |
| `kb_b_sat` | K_b^sat | Saturated bulk modulus | Pa |
| `Eb` | E_b | Dry Young's modulus | Pa |
| `nub` | ν_b | Dry Poisson's ratio | - |

### Output Matrices

| Variable | Description |
|----------|-------------|
| `cb3d_gas_LST_3D` | Stiffness matrix at low frequency (LF) |
| `c3d_PF_LST` | Stiffness matrix at plateau frequency (PF) |
| `c3d_HF_LST` | Stiffness matrix at high frequency (HF) |
| `v_p_anis` | P-wave velocity [angle × frequency] |
| `v_sv_anis` | S-wave velocity [angle × frequency] |

---

## Appendix: Key Equations Summary

### Gassmann's Equation (Isotropic)

$$K^{sat} = K_{dry} + \frac{\alpha^2 M}{1}, \quad \alpha = 1 - \frac{K_{dry}}{K_s}, \quad M = \frac{K_s}{(1-K_{dry}/K_s) - \phi(1-K_s/K_f)}$$

### Anisotropic Gassmann

$$C_{ij}^{sat} = C_{ij}^{dry} + \alpha_i \alpha_j M$$

### Linear Slip Theory

$$\mathbf{S}_{total} = \mathbf{S}_{background} + \sum_i \mathbf{S}_{fractures,i}$$

### Saturated Fracture Compliance (Guo et al. Eq. 33)

$$Z_N^{sat} = \frac{Z_N^{dry}}{1 + \frac{K_f \Delta_N}{C_b \phi_f (1-\Delta_N)(1 - K_f/K_b^{sat})}}$$

### Phase Velocity

$$V = \frac{\omega}{\text{Re}(k)}$$

---

## References

1. **Guo, J., Rubino, J.G., Glubokovskikh, S., & Gurevich, B.** (2017). Effects of fracture intersections on seismic dispersion: theoretical predictions versus numerical simulations. *Geophysical Prospecting*, 65, 1264-1276.

2. **Gassmann, F.** (1951). Elastic waves through a packing of spheres. *Geophysics*, 16(4), 673-685.

3. **Schoenberg, M., & Sayers, C.M.** (1995). Seismic anisotropy of fractured rock. *Geophysics*, 60(1), 204-211.

4. **Gurevich, B.** (2003). Elastic properties of saturated porous rocks with aligned fractures. *Journal of Applied Geophysics*, 54, 203-218.

5. **Quiroga, L.A., et al.** (2022). Seismic attenuation and dispersion in fractured rocks. *Geophysical Journal International*.

6. **Ziegler, M., & Valley, B.** (2021). Evaluation of the Basel-1 enhanced geothermal system. *Geothermics*.

7. **Batzle, M., & Wang, Z.** (1992). Seismic properties of pore fluids. *Geophysics*, 57(11), 1396-1408.

8. **Zhou, C., et al.** (2023). Fracture compliance estimation from seismic data. [Representative of 10-100 m scale fractures]
