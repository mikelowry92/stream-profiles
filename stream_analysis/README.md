# Stream analysis of the combined DEM

One command takes the combined DEM to stream profiles, steepness (ksn), concavity, their relationships with
easting and flow direction, GIS layers and figures. Every parameter is in `config.toml`; every choice is
explained in `DECISIONS.md`; what a run actually did is written to `out/run_log.md`.

Running it twice on the same DEM with the same `config.toml` gives byte-identical tables.

## Run it

1. Install Python 3.13 (3.11 and 3.12 also have builds of every package; 3.13 is what was tested).
2. In this folder:

   ```bash
   python -m venv .venv
   ```

   ```bash
   .venv\Scripts\activate
   ```

   (on macOS or Linux: `source .venv/bin/activate`)

   ```bash
   pip install -r requirements.txt
   ```

3. Open `config.toml` and set `dem = "..."` to the combined DEM.
4. Run:

   ```bash
   python run_all.py
   ```

On the 30 m test mosaic (41.5 million cells) the whole run took under 2 minutes and peaked at 2.7 GB of memory.
Step 1 will take longer on the 2.3 GB file because it has to read and hash all of it. Memory in step 2 scales
with the number of working cells: roughly 70 bytes per cell.

Each step can also be run on its own (`python 03_metrics.py`), which is useful after changing a setting that
only affects later steps.

## Check these first

1. **`out/figures/fig1_basin_selection.png`**: are the blue basins the ones you mean by "south coast", and does
   the coastline look right? A basin is selected when it reaches the body of sea that touches the southern edge
   of the DEM and lies wholly inside the DEM. `outlet_lat_max` and the optional longitude limits in `config.toml`
   can narrow that further.
2. **`out/run_log.md`**: input DEM details, how many basins were selected and excluded, and how many basins
   were large enough for each concavity method.
3. **`out/validation_tecdem.csv`** and `fig8_validation`: agreement with the hand-picked TecDEM streams.

## What comes out (`out/`)

| File | One row per | Contents |
|---|---|---|
| `channel_nodes.csv` | channel cell | The stream profiles: position, raw and imposed elevation, drainage area, distance from outlet, chi, basin, path, trunk flag, Strahler order. `down` is the node it drains to. |
| `segments.csv` | 1 km segment | ksn, R², flow azimuth, easting, drainage area, mean elevation, drop, distance from outlet. |
| `basins.csv` | basin | Area, relief, ksn (three versions), mean flow azimuth, concavity by both methods with quality flags, knickpoint count. |
| `knickpoints.csv` | knickpoint | Position, elevation, drainage area on basin trunks. |
| `outlets_all.csv` | channel outlet | Every outlet on the DEM with the reason it was selected or excluded. |
| `ksn_by_easting.csv`, `ksn_by_azimuth.csv` | bin | Median and quartiles of segment ksn per 10 km of easting and per compass sector. |
| `ksn_theta_sensitivity.csv` | easting bin | Median segment ksn at the reference concavity and at 0.3 and 0.6, raw and divided by each one's overall median. |
| `ksn_by_elevation_easting.csv` | elevation band and easting bin | Median segment ksn, to show where along the streams the steepness is. |
| `ksn_elevation_trend_by_basin.csv` | basin with at least 5 segments | Rank correlation of segment ksn with elevation inside the basin (positive = steeper upstream). |
| `ksn_by_axis_angle.csv` | longitude band and angle bin | Median and quartiles of segment ksn by angle between flow direction and the 195° axis. |
| `terrace_vs_ksn.csv`, `terrace_stats.csv` | listed stream; test | Only if `terrace_rates.csv` is present: uplift rate, matched basin, match distance, basin median ksn; and the rank correlations. |
| `segments_lithology.csv`, `basins_lithology.csv` | segment; basin | Only if geology shapefiles are present: map unit, formation and lithology class, and ksn relative to its class, unit and easting bin. |
| `ksn_by_lithology.csv`, `ksn_lithology_easting.csv`, `lithology_stats.csv` | class; easting bin; test | ksn by lithology class; ksn along the coast as measured and with rock type held fixed; the tests and R² values. |
| `stats.csv` | test | Every statistical test: what was tested, at which level, statistic, p, n. |
| `concavity_ols.csv` | predictor | Regression of concavity on all factors together. |
| `validation_tecdem.csv` | TecDEM trace | ksn from TecDEM's stored profile and from this pipeline on the same trace. |
| `streams.gpkg` | | GIS layers in one GeoPackage (opens in QGIS and ArcGIS Pro): `basins`, `segments_1km`, `trunks`, `outlets_all`, `knickpoints`, `tecdem_traces`, all with the attributes above. |
| `figures/` | | Figures 1-14 as PNG and PDF, and `profile_atlas.pdf` (long profile and chi plot for the 40 largest basins). |
| `provenance.json` | | DEM file name, size and SHA-256 checksum, code version, the full configuration, and the version of every package. |
| `run_log.md` | | What this run did, in words and counts. |
| `dem_work.tif`, `mask.tif`, `basins.tif`, `basins_base.csv`, `chi_grid.npy` | | Intermediate grids and tables. |

Key columns:

- `ksn`: normalised steepness index, reference concavity and reference area from `config.toml` (0.45 and 1 m² give units of m^0.9).
- `ksn_theta_0p3`, `ksn_theta_0p6`: ksn recomputed at reference concavities 0.3 and 0.6 (units m^0.6 and m^1.2, so compare patterns, not values).
- `azimuth`: direction of flow as a compass bearing, 0 = towards north, 90 = towards east.
- `theta_sa`, `theta_sa_ok`: slope-area concavity, and whether the basin met the minimum-bins rule.
- `theta_chi_median`, `theta_chi_q25`, `theta_chi_q75`, `theta_chi_ok`: chi-disorder concavity (median and quartiles over tributary combinations), and whether the basin met the minimum-tributaries rule. `theta_chi` is the value using all tributaries at once.
- `easting_km`: for segments, the segment midpoint; for basins, the basin centroid (UTM 48S).

The ksn map (`fig2_map_ksn`) uses matplotlib's multi-colour "turbo" scale (blue = low, red = high). To change it, add a
line such as `ksn_colormap = "viridis"` under `[relationships]` in `config.toml` ("viridis" is the colour-blind-safe choice).

To start profiles at a fixed elevation instead of sea level, add `base_level_m = 10` (or another value) under `[basins]`
in `config.toml`; see item 2.9 in `DECISIONS.md` and `out/zero_ksn_by_elevation.csv`.

Every figure carries the DEM checksum, code version and run date in its bottom-right corner.

## Describing the method in the paper

A template. Take the bracketed values from `out/run_log.md` and `out/provenance.json`.

> The DEM [source, from Logan] was reprojected to WGS 84 / UTM zone 48S and resampled to [30] m by averaging. Cells at
> or below 0 m connected to the edge of the DEM were treated as sea. Flow directions (D8), drainage area and the
> channel network were derived with TopoToolbox for Python [version] (Schwanghart & Scherler, 2014), with channels
> starting at a drainage area of 1 km². All [N] basins that reach the sea south of [6.6]°S and lie entirely within
> the DEM were analysed. Channel elevations were constrained to decrease downstream. Normalised steepness (ksn) was
> calculated as the least-squares slope of elevation against chi (Perron & Royden, 2013) with a reference concavity
> of 0.45 and a reference area of 1 m², for non-overlapping 1 km channel segments and for each basin. Basin concavity
> was estimated by regression of log-binned slope-area data (Wobus et al., 2006) and by minimising chi-elevation
> disorder (Hergarten et al., 2016; Mudd et al., 2018). The analysis scripts, written with the assistance of an AI
> coding tool, and all parameter values are archived at [repository URL, commit].

## Validation: what it does and what it needs from you

`DEM Analysis/S08E106_stream.mat` holds 22 stream traces picked in TecDEM, with their elevations, drainage areas and
distances. Step 5 applies the same ksn formula to those stored profiles and to this pipeline's channels along the same
traces, and writes both values side by side.

**Terrace uplift rates.** `terrace_rates.csv` in this folder lists a rate and a stream-mouth position per stream
(columns `stream,rate_mm_yr,mouth_lon,mouth_lat`). Step 6 matches each mouth to a coastal basin and compares the rate
with that basin's median ksn (`fig13_terrace_vs_ksn`). The file ships with the ten rates from the earlier re-analysis:
check every row, and replace or extend it when new terrace results are available. Delete the file to skip the step.

**Rock type.** Make a folder `geology/` in this folder and unzip the geological map shapefiles into it (polygons with
columns `SYMBOLS`, `FORMATION` and `CLASS_LITH`). Step 7 then gives every segment a map unit and lithology class and
compares ksn with and without rock type held fixed (`fig14_lithology`). The folder is ignored by git. Before citing,
establish where the map comes from: the files tested were downloaded from an aggregator site and appear to be the
Geological Agency of Indonesia's digital geology compiled from its systematic map sheets; the original publisher,
scale and licence need confirming. `lithology_classes.csv` lists the class labels that are merged.

The published Table 1 values are **not** compared automatically, because the trace numbers in that file do not line up
with the stream numbers in Table 1. If you can say which trace is which Table 1 stream (the traces are in
`streams.gpkg`, layer `tecdem_traces`), put a file `table1_mapping.csv` in this folder with columns
`trace,stream_code,table1_ksn` and rerun step 5; the Table 1 values are then added to the validation table.

## What was tested before handing this over

The combined DEM was not available where this was written, so the pipeline was tested on a mosaic of the three SRTM
tiles already in the repository (S08E106, 107, 108):

- `python methods.py` recovers a known ksn (50) and concavity (0.5) from synthetic channels with all three methods.
- TopoToolbox's chi was compared with an independent hand integration over 346,754 nodes: largest difference 0.0008.
- The full pipeline ran at 30 m and at 90 m; rerunning gave identical CSV files.
- Validation on that mosaic, for the 12 TecDEM traces matched over at least 90% of their length with drainage area
  within 10%: pipeline ksn / TecDEM-profile ksn had a median of 1.05 (range 0.96-1.15).
- Two things about the TecDEM data came out of the validation: its stored along-stream distance adds one cell width
  per node even for diagonal steps (stored length is a median 0.81 of the length measured along the trace), and its
  drainage areas are cut off at the tile edge for three traces (up to 13 times smaller than on the joined DEM).

## Not included

- Rock type: waiting for the geological map shapefile.
- Marine terraces: waiting for Logan's shapefile.
- The combined DEM itself and the `out/` folder are not in the repository (`out/` is git-ignored; the DEM exceeds
  GitHub's file-size limits). `provenance.json` records the DEM's checksum so a run can be tied to the exact file.
