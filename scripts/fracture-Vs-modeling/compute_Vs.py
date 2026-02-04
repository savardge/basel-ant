"""
Compute Vs for connected vs unconnected fracture networks
Original MATLAB code by Nicolas D. Barbosa translated to Python by G. Savard
Using parameters from Savard et al. (Table S1) for URG crystalline basement
Based on Guo et al. (2017) methodology
"""

import numpy as np

# =============================================================================
# INPUT PARAMETERS - From Savard et al. (Table S1)
# =============================================================================

# Rock physical properties
# Based on E = 65 GPa (Ziegler & Valley 2021) and nu = 0.22 (typical granite)
# mu = E/(2*(1+nu)) = 26.64 GPa
# K = E/(3*(1-2*nu)) = 38.69 GPa
mum_b = 26.64e9     # Background shear modulus (Pa)
kb_b = 38.69e9      # Background drained bulk modulus (Pa)
ks_b = 45e9         # Grain bulk modulus (Pa) - Quiroga 2022
phi_b = 0.01        # Background porosity - 1% (crystalline basement)
vol_f = 1e-3        # Fracture volume fraction - Quiroga 2022
rhos_b = 2.65e3     # Grain density (kg/m^3) - quartz-feldspar average

# Fluid properties at reservoir conditions (~180C) - Batzle & Wang 1992
kf_b = 2.3e9        # Fluid bulk modulus (Pa)
rhof_b = 1.07e3     # Fluid density (kg/m^3)

# Fracture compliance (10-100 m scale fractures)
Z11_dry = 2e-11     # Normal compliance (Pa^-1)
Z44_dry = Z11_dry   # Shear compliance (Pa^-1)
Z66_dry = 2 * Z44_dry

# =============================================================================
# Bulk density calculation
# =============================================================================
rob_avg = phi_b * rhof_b + (1 - phi_b) * rhos_b

# =============================================================================
# COMPUTE AUXILIARY PARAMETERS
# =============================================================================
L_b = kb_b + 4 * mum_b / 3              # Background drained P-wave modulus
alfa_b = 1 - kb_b / ks_b                # Background Biot parameter
kav_b = 1 / ((alfa_b - phi_b) / ks_b + phi_b / kf_b)  # Biot M
C_b = L_b + alfa_b**2 * kav_b           # Background undrained P-wave modulus
kb_b_sat = kb_b + alfa_b**2 * kav_b     # Background saturated bulk modulus

gammab = mum_b / L_b
Eb = (3 - 4 * gammab) / (1 - gammab) * mum_b    # Background Young modulus
nub = (0.5 - gammab) / (1 - gammab)             # Background Poisson ratio

# =============================================================================
# COMPLIANCE AND STIFFNESS MATRICES
# =============================================================================

# Compliance matrix of dry background (6x6)
Sb3d_dry = np.array([
    [1/Eb, -nub/Eb, -nub/Eb, 0, 0, 0],
    [-nub/Eb, 1/Eb, -nub/Eb, 0, 0, 0],
    [-nub/Eb, -nub/Eb, 1/Eb, 0, 0, 0],
    [0, 0, 0, 1/mum_b, 0, 0],
    [0, 0, 0, 0, 1/mum_b, 0],
    [0, 0, 0, 0, 0, 1/mum_b]
])

# Stiffness matrix of isotropic saturated background (Gassmann)
Cb = np.array([
    [C_b, C_b - 2*mum_b, C_b - 2*mum_b, 0, 0, 0],
    [C_b - 2*mum_b, C_b, C_b - 2*mum_b, 0, 0, 0],
    [C_b - 2*mum_b, C_b - 2*mum_b, C_b, 0, 0, 0],
    [0, 0, 0, mum_b, 0, 0],
    [0, 0, 0, 0, mum_b, 0],
    [0, 0, 0, 0, 0, mum_b]
])
Sb = np.linalg.inv(Cb)

# Dry fracture compliance matrix (two orthogonal sets)
Sf3d_dry_frac = np.array([
    [Z11_dry, 0, 0, 0, 0, 0],
    [0, Z11_dry, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0],
    [0, 0, 0, Z44_dry, 0, 0],
    [0, 0, 0, 0, Z44_dry, 0],
    [0, 0, 0, 0, 0, Z66_dry]
])

# =============================================================================
# LOW FREQUENCY LIMIT (full pressure equilibration)
# =============================================================================
S3d_LST_dry = Sb3d_dry + Sf3d_dry_frac
C3d_LST_dry = np.linalg.inv(S3d_LST_dry)

alfa1_gas = 1 - (C3d_LST_dry[0,0] + C3d_LST_dry[0,1] + C3d_LST_dry[0,2]) / 3 / ks_b
alfa2_gas = 1 - (C3d_LST_dry[1,0] + C3d_LST_dry[1,1] + C3d_LST_dry[1,2]) / 3 / ks_b
alfa3_gas = 1 - (C3d_LST_dry[2,0] + C3d_LST_dry[2,1] + C3d_LST_dry[2,2]) / 3 / ks_b
alfa_gas_LST = np.array([alfa1_gas, alfa2_gas, alfa3_gas, 0, 0, 0])

k_star_gas = np.sum(C3d_LST_dry[0:3, 0:3]) / 9
M_gas_LST = ks_b / ((1 - k_star_gas / ks_b) - (phi_b + vol_f) * (1 - ks_b / kf_b))

cb3d_gas_LST_3D = C3d_LST_dry + np.outer(alfa_gas_LST, alfa_gas_LST) * M_gas_LST

# =============================================================================
# PLATEAU FREQUENCY (connected fractures, isolated from background)
# This is the regime relevant for passive seismic (0.1-10 Hz)
# =============================================================================
S3d_LST_dry1 = Sb + Sf3d_dry_frac
C3d_LST_dry1 = np.linalg.inv(S3d_LST_dry1)

alfa1_gas = 1 - (C3d_LST_dry1[0,0] + C3d_LST_dry1[0,1] + C3d_LST_dry1[0,2]) / 3 / kb_b_sat
alfa2_gas = 1 - (C3d_LST_dry1[1,0] + C3d_LST_dry1[1,1] + C3d_LST_dry1[1,2]) / 3 / kb_b_sat
alfa3_gas = 1 - (C3d_LST_dry1[2,0] + C3d_LST_dry1[2,1] + C3d_LST_dry1[2,2]) / 3 / kb_b_sat
alfa_gas_LST = np.array([alfa1_gas, alfa2_gas, alfa3_gas, 0, 0, 0])

k_star_gas = np.sum(C3d_LST_dry1[0:3, 0:3]) / 9
M_gas_LST = kb_b_sat / ((1 - k_star_gas / kb_b_sat) - vol_f * (1 - kb_b_sat / kf_b))

c3d_PF_LST = C3d_LST_dry1 + np.outer(alfa_gas_LST, alfa_gas_LST) * M_gas_LST

# =============================================================================
# HIGH FREQUENCY LIMIT (all compartments isolated)
# Guo et al. (2017) Eq. 33-36
# =============================================================================
deltan1 = C_b * Z11_dry / (1 + C_b * Z11_dry)
Z11_sat = Z11_dry / (1 + (kf_b * deltan1 / (C_b * vol_f * (1 - deltan1))) * (1 / (1 - kf_b / kb_b_sat)))
Z22_sat = Z11_sat
Z44_sat = Z44_dry  # Shear compliance unchanged by fluid
Z55_sat = Z44_dry
Z66_sat = Z66_dry

Sf3d_sat_frac = np.array([
    [Z11_sat, 0, 0, 0, 0, 0],
    [0, Z22_sat, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0],
    [0, 0, 0, Z44_sat, 0, 0],
    [0, 0, 0, 0, Z55_sat, 0],
    [0, 0, 0, 0, 0, Z66_sat]
])

S3d_LST_sat = Sb + Sf3d_sat_frac
c3d_HF_LST = np.linalg.inv(S3d_LST_sat)

# =============================================================================
# COMPUTE VELOCITIES AT 45 DEGREES
# =============================================================================
def compute_velocity(C11, C12, C22, C66, C16, C26, rho, theta):
    """Solve Christoffel equation for P and S wave velocities"""
    omega = 1.0  # Cancels out in velocity calculation

    s = np.sin(theta)
    c = np.cos(theta)

    P = C11 * s**2 + 2 * C16 * s * c + C66 * c**2
    Q = 2 * C26 * s * c + C66 * s**2 + C22 * c**2
    R = (C12 + C66) * s * c + C16 * s**2 + C26 * c**2

    ec1 = P * Q - R**2
    ec2 = -omega**2 * rho * (P + Q)
    ec3 = omega**4 * rho**2

    coeffs = [ec1, 0, ec2, 0, ec3]
    k = np.roots(coeffs)

    # Select physical solutions (positive real part)
    k_pos = k[np.real(k) >= 0]
    v = omega / np.real(k_pos)

    # P-wave has higher velocity, S-wave has lower
    v_p = np.max(v)
    v_s = np.min(v[v > 0])

    return v_p, v_s

theta = 45 * np.pi / 180

# Extract stiffness components for each frequency regime
# Low Frequency
C11_LF, C12_LF, C22_LF, C66_LF = cb3d_gas_LST_3D[0,0], cb3d_gas_LST_3D[0,1], cb3d_gas_LST_3D[1,1], cb3d_gas_LST_3D[5,5]
C16_LF, C26_LF = cb3d_gas_LST_3D[0,5], cb3d_gas_LST_3D[1,5]

# Plateau Frequency (connected fractures)
C11_PF, C12_PF, C22_PF, C66_PF = c3d_PF_LST[0,0], c3d_PF_LST[0,1], c3d_PF_LST[1,1], c3d_PF_LST[5,5]
C16_PF, C26_PF = c3d_PF_LST[0,5], c3d_PF_LST[1,5]

# High Frequency (disconnected fractures)
C11_HF, C12_HF, C22_HF, C66_HF = c3d_HF_LST[0,0], c3d_HF_LST[0,1], c3d_HF_LST[1,1], c3d_HF_LST[5,5]
C16_HF, C26_HF = c3d_HF_LST[0,5], c3d_HF_LST[1,5]

# Compute velocities
Vp_LF, Vs_LF = compute_velocity(C11_LF, C12_LF, C22_LF, C66_LF, C16_LF, C26_LF, rob_avg, theta)
Vp_PF, Vs_PF = compute_velocity(C11_PF, C12_PF, C22_PF, C66_PF, C16_PF, C26_PF, rob_avg, theta)
Vp_HF, Vs_HF = compute_velocity(C11_HF, C12_HF, C22_HF, C66_HF, C16_HF, C26_HF, rob_avg, theta)

# =============================================================================
# RESULTS
# =============================================================================
print("=" * 70)
print("COMPUTE Vs FOR URG CRYSTALLINE BASEMENT")
print("Parameters from Savard et al. (Table S1)")
print("=" * 70)

print("\n--- Input Parameters ---")
print(f"Shear modulus (mum_b):      {mum_b/1e9:.1f} GPa")
print(f"Bulk modulus (kb_b):        {kb_b/1e9:.1f} GPa")
print(f"Grain modulus (ks_b):       {ks_b/1e9:.1f} GPa")
print(f"Background porosity:        {phi_b*100:.1f}%")
print(f"Fracture volume fraction:   {vol_f*100:.2f}%")
print(f"Dry normal compliance:      {Z11_dry:.1e} Pa^-1")
print(f"Bulk density:               {rob_avg:.1f} kg/m^3")

print("\n--- Vs at 45° incidence ---")
print(f"Low Frequency (LF):         {Vs_LF:.1f} m/s")
print(f"Plateau Frequency (PF):     {Vs_PF:.1f} m/s  <-- Connected fractures (passive seismic)")
print(f"High Frequency (HF):        {Vs_HF:.1f} m/s  <-- Disconnected fractures (sonic logs)")

print("\n--- Vp at 45° incidence ---")
print(f"Low Frequency (LF):         {Vp_LF:.1f} m/s")
print(f"Plateau Frequency (PF):     {Vp_PF:.1f} m/s")
print(f"High Frequency (HF):        {Vp_HF:.1f} m/s")

print("\n--- Vs Reduction due to Connectivity ---")
Vs_reduction = (Vs_HF - Vs_PF) / Vs_HF * 100
Vs_reduction_abs = Vs_HF - Vs_PF
print(f"Vs(HF) - Vs(PF):            {Vs_reduction_abs:.1f} m/s")
print(f"Relative reduction:         {Vs_reduction:.1f}%")

print("\n--- Comparison with Intact Rock ---")
# Compute intact rock velocity (no fractures)
Cb_intact = Cb  # Saturated background without fractures
Vp_intact = np.sqrt(Cb_intact[0,0] / rob_avg)
Vs_intact = np.sqrt(Cb_intact[3,3] / rob_avg)
print(f"Intact Vs:                  {Vs_intact:.1f} m/s")
print(f"Vs reduction (PF vs intact): {(Vs_intact - Vs_PF) / Vs_intact * 100:.1f}%")
print(f"Vs reduction (HF vs intact): {(Vs_intact - Vs_HF) / Vs_intact * 100:.1f}%")

print("\n" + "=" * 70)
print("KEY INSIGHT: At passive seismic frequencies (0.2-2 Hz),")
print(f"connectivity alone reduces Vs by {Vs_reduction:.1f}% ({Vs_reduction_abs:.0f} m/s)")
print("without any change in fracture density or compliance.")
print("=" * 70)
