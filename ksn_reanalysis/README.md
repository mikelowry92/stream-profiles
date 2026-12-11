# Segment-based k_sn re-analysis (SW Java)

Independent re-run of the channel steepness analysis in *West Java Streams v12.10.24*,
using the 1 arc-second (~30 m) tiles `DEM TIFs/mygeodata/S08E106.tif` and `S08E107.tif`.

## Method
- Tiles merged, projected to UTM 48S at 30 m; cells at or below sea level removed.
- D8 flow routing (TopoToolbox for Python), channels where drainage area >= 1 km².
- Elevations along channels smoothed by minima imposition.
- k_sn = Δz / Δχ over 2 km of channel, θ_ref = 0.45, A0 = 1 m² (units m^0.9).
- One value per independent 2 km segment; flow azimuth measured over the same 2 km.
- Kept only basins that reach the south coast and are not cut by the 7°S or 108°E tile edge:
  2,677 segments in 110 basins.

## Result
| | Value |
|---|---|
| Median k_sn, west tile (106–107°E) | 19 |
| Median k_sn, east tile (107–108°E) | 60 |
| Median k_sn, segments within 25° of N–S (195° axis) | 48 |
| Median k_sn, segments within 25° of E–W | 25 |
| Variance in log k_sn explained by location (10 km blocks) | 55% |
| N–S / E–W steepness ratio with location held fixed | 1.2 (95% CI 1.03–1.42) |

Channels flowing across the fold axis are about twice as steep as those flowing along it,
not seven times, and most of that difference is because N–S channels are concentrated in the
steep eastern highlands. Within a 10 km block the difference is about 20%.
The result is stable for θ_ref 0.35–0.55 and segment lengths of 1–5 km.

## Limits
- Flow azimuth is local (2 km), not head-to-mouth as in the manuscript's Table 1.
- No lithology control: a digital geologic map is needed to separate rock strength from uplift.
- Basins whose headwaters lie north of 7°S are excluded because the tile cuts them.

## Files
- `01_prepare_dem.py` – merge and project the tiles (`python 01_prepare_dem.py "DEM TIFs/mygeodata"`)
- `02_ksn_segments.py` – flow routing, χ, k_sn; writes `segments.csv`, `basins.csv`
- `03_orientation_stats.py` – orientation vs location statistics
- `04_figures.py` – `fig_ksn_map.png`, `fig_ksn_location_vs_orientation.png`

Requires: `pip install topotoolbox rasterio scipy matplotlib pyproj pandas`
