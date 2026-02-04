# Cross-Correlation Functions (CCF) Data

This directory contains ambient noise cross-correlation stack data for the Riehen study area.

## File

**`riehen_ncfs_wCH_normZ_Allstack_pws_ZZ.npz`**

Filename components:
- `riehen`: Study area (Basel/Riehen region)
- `ncfs`: Noise Cross-correlation Functions
- `wCH`: Includes Swiss Seismological Service (CH) network stations
- `normZ`: Normalized, Z (vertical) component
- `Allstack`: All available time windows stacked (passed QC)
- `pws`: Phase-Weighted Stack method
- `ZZ`: Vertical-to-Vertical component correlation

## Data Fields

| Field | Shape | Dtype | Description |
|-------|-------|-------|-------------|
| `ncts` | (25651, 9001) | float32 | Cross-correlation functions in time domain |
| `ncfs` | (25651, 9216) | complex64 | Cross-correlation functions in frequency domain |
| `t` | (9001,) | float64 | Time lag array [seconds], range: -180 to +180 s |
| `f` | (9216,) | float64 | Frequency array [Hz], range: -12.5 to +12.5 Hz |
| `dt` | scalar | float64 | Sampling interval [seconds] = 0.04 s (25 Hz) |
| `maxlag` | scalar | int64 | Maximum lag time [seconds] = 180 s |

### Station Information

| Field | Shape | Dtype | Description |
|-------|-------|-------|-------------|
| `station_source` | (25651,) | bytes | Source station code (e.g., `RI.LOR18`, `CH.SBAV`) |
| `station_receiver` | (25651,) | bytes | Receiver station code |
| `latitude_source` | (25651,) | float64 | Source station latitude [degrees] |
| `longitude_source` | (25651,) | float64 | Source station longitude [degrees] |
| `latitude_receiver` | (25651,) | float64 | Receiver station latitude [degrees] |
| `longitude_receiver` | (25651,) | float64 | Receiver station longitude [degrees] |

### Geometry

| Field | Shape | Dtype | Description |
|-------|-------|-------|-------------|
| `r` | (25651,) | float64 | Inter-station distance [km], range: 0.03 - 73.3 km |
| `azimuth` | (25651,) | float64 | Azimuth from source to receiver [degrees], range: 0 - 180° |
| `backazimuth` | (25651,) | float64 | Back-azimuth from receiver to source [degrees], range: 180 - 360° |

### Quality Control

| Field | Shape | Dtype | Description |
|-------|-------|-------|-------------|
| `numgood` | (25651,) | float64 | Number of good time windows used in stacking (148 - 3776) |

## Usage Example

```python
import numpy as np

# Load the data
data = np.load('riehen_ncfs_wCH_normZ_Allstack_pws_ZZ.npz')

# Access time-domain cross-correlations
ncts = data['ncts']  # Shape: (n_pairs, n_samples)
t = data['t']        # Time lag array

# Access station pair information
r = data['r']        # Inter-station distances
stations_src = data['station_source']
stations_rcv = data['station_receiver']

# Example: Get CCF for a specific station pair
idx = 0
ccf = ncts[idx, :]
dist = r[idx]
print(f"Station pair: {stations_src[idx].decode()} - {stations_rcv[idx].decode()}")
print(f"Distance: {dist:.2f} km")

data.close()
```

## Notes

- Total number of station pairs: 25,651
- Networks included: RI (Riehen nodal array), CH (Swiss permanent network)
- The cross-correlations are symmetric around t=0, representing causal and acausal parts
- Phase-weighted stacking enhances coherent signals and suppresses incoherent noise
