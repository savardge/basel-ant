# Station Information

This directory contains station coordinates for the seismic networks used in the Riehen ambient noise tomography study.

![Station Map](station_map.png)

## Files

| File | Description |
|------|-------------|
| `stations_all.csv` | Station coordinates in multiple reference systems |
| `station_map.png` | Station location map with satellite background |

## Networks

| Network | Description | Stations |
|---------|-------------|----------|
| `RI` | Riehen nodal array (temporary deployment) | 198 |
| `CH` | Swiss Seismological Service (SED) permanent stations | 32 |
| **Total** | | **230** |

## Station File: `stations_all.csv`

### Columns

| Column | Description | Units |
|--------|-------------|-------|
| `network` | Network code | `RI` or `CH` |
| `station` | Station code | e.g., `BAS01`, `SBAV` |
| `longitude` | WGS84 longitude | degrees |
| `latitude` | WGS84 latitude | degrees |
| `elevation` | Surface elevation | meters |
| `X_LV95` | Swiss LV95 Easting | meters |
| `Y_LV95` | Swiss LV95 Northing | meters |
| `X_UTM32N` | UTM Zone 32N Easting | meters |
| `Y_UTM32N` | UTM Zone 32N Northing | meters |
| `serial_number` | Instrument serial number (RI only) | - |

## Coordinate Reference Systems

| CRS | EPSG | Description |
|-----|------|-------------|
| WGS84 | 4326 | Global geographic coordinates |
| CH1903+/LV95 | 2056 | Swiss national coordinate system |
| WGS84/UTM Zone 32N | 32632 | Universal Transverse Mercator |

## Usage Example

```python
import pandas as pd

# Load station file
stations = pd.read_csv('stations_all.csv')

# Filter by network
ri_stations = stations[stations['network'] == 'RI']
ch_stations = stations[stations['network'] == 'CH']

# Get coordinates for a specific station
sta = stations[stations['station'] == 'RIE01']
lon, lat = sta['longitude'].values[0], sta['latitude'].values[0]
```
