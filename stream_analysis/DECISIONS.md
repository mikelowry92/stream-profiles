# Decisions and assumptions

Every choice the pipeline makes, step by step: what was chosen, why, what the alternative is, and
which line of `config.toml` controls it. Nothing here is a result. The numbers a given run produced
are in `out/run_log.md`; this file is the reasoning that does not change from run to run.

References are listed at the bottom. They were written from memory of the literature, so check each
one against the original before citing it.

## Step 1. DEM preparation (`01_prepare_dem.py`)

| # | Decision | Setting | Why | Alternative |
|---|---|---|---|---|
| 1.1 | Work on a metric grid, WGS 84 / UTM zone 48S. | `dem.work_crs` | Slope, distance and drainage area need metres. Zone 48S covers 102-108°E and matches the eastings already used in this project (for example "775-825 km"). | UTM 49S for the part east of 108°E. Staying in zone 48S out to 109°E stretches lengths by about 0.2% there, far below other uncertainties. |
| 1.2 | Working cell size 30 m. | `dem.cell_m` | Flow routing needs roughly 70 bytes of memory per cell (measured: 2.7 GB for 41.5 million cells). A 2.3 GB DEM at its native cell size would need tens of GB. 30 m is also the cell size of the SRTM data the earlier work used, which keeps old and new comparable. | Any value. A smaller cell keeps more detail and needs more memory. Results do change with cell size (see "Sensitivity" below), so report the value used. |
| 1.3 | Resample with GDAL "average". | `dem.resampling` | When going from a fine DEM to a coarser grid, averaging uses every source cell. Nearest-neighbour would pick one in many and add noise. | "bilinear" if the DEM is already close to `cell_m`. |
| 1.4 | Sea = cells at or below 0 m, or nodata, that connect (8-neighbour) to the edge of the grid. | `dem.sea_level_m` | An objective rule that needs no coastline file. | A coastline shapefile. |
| 1.5 | Cells at or below 0 m (or nodata) that are surrounded by land are kept as flat land at sea level. | (follows 1.4) | On the SRTM test data, river mouths are flattened to 0 m and many are cut off from the open sea by one or two cells. Treating them as sea made 170 channel outlets end inland. As flat land, flow is routed across them to the real coast. | Treat as sea (rejected for the reason above). Their total area is reported in the run log. |
| 1.6 | The smallest rectangle (in the DEM's own coordinates) that holds every cell with a value is the DEM's extent. Empty cells outside it are "beyond the DEM"; empty cells inside it are sea. | none | The combined DEM is padded with empty cells on all sides (data stop at 6.75°S, the file at 6.71°S). Using the file's rectangle made that padding look like sea, so north-flowing rivers cut off at 6.75°S were selected as coastal basins. | Supply the true extent by hand. Needed only if the sea is stored as empty cells **and** a basin sits at the extreme tip of the land; the run log reports how the sea is stored. |

**Assumptions.** (a) Inside the rectangle that holds the data, nodata means sea or water, not missing land. (b) Elevations are
relative to a datum where 0 m is close to sea level. (c) The DEM has had no hydrological conditioning that needs undoing.
Check (a) and (b) on `fig1_basin_selection`: if the coast looks wrong, they do not hold for this DEM.

## Step 2. Flow routing, channels, basins (`02_streams.py`)

| # | Decision | Setting | Why | Alternative |
|---|---|---|---|---|
| 2.1 | TopoToolbox (Python, version in `requirements.txt`) for flow routing, drainage area, the stream network, chi, minima imposition and knickpoints. | none | An established, published, open-source toolbox (Schwanghart & Scherler, 2014). No routing code was written for this project. | LSDTopoTools, TecDEM, ArcGIS Hydrology. |
| 2.2 | D8 flow directions (each cell drains to its steepest neighbour); sinks resolved with TopoToolbox defaults (fill, then carve through flats). | none | The standard for channel-profile work; chi and slope-area methods assume one flow path per cell. | D-infinity or multiple-flow routing (not suitable for single-thread profiles). |
| 2.3 | Channels begin where drainage area reaches 1 km². The same number is the minimum basin size. | `basins.min_area_km2` | Your instruction. Also within the 0.1-5 km² range where slope-area data usually change from hillslope/debris-flow to fluvial scaling (Montgomery & Foufoula-Georgiou, 1993; Wobus et al., 2006). | A threshold picked per basin from its slope-area plot. Objective only if a rule is written down; not done here. |
| 2.4 | A basin is "south coast" if its outlet touches the body of sea that reaches the southern edge of the DEM. Outlets on any other body of sea are listed as `other_sea` and excluded. Optional latitude and longitude limits can narrow the selection further. | `basins.outlet_lat_max`, `outlet_lon_min`, `outlet_lon_max` (optional) | The combined DEM's north-east corner includes the Java Sea coast near Cirebon, at 6.76-6.88°S, while the south coast in the north-west corner lies at 6.96-6.99°S; no single latitude separates them reliably. On this DEM the Java Sea and the Indian Ocean are separate bodies of water, and only the Indian Ocean reaches the southern edge, so the rule needs no hand-picked number. The first version used a latitude line alone (6.6°S) and selected north-flowing basins. | A polygon drawn by hand, or the optional limits. **Check `fig1_basin_selection`**: the rule fails if the two seas join inside the DEM (for example if it reached round the western end of Java). |
| 2.5 | Basins that touch the edge of the DEM are excluded. | none | Their drainage area is incomplete, so chi and ksn would be wrong. They are listed in `outlets_all.csv` as `cut_by_dem_edge`. | Keep them and flag them. |
| 2.6 | Elevations along channels are forced never to rise downstream ("minima imposition"). | none | DEM noise creates small uphill steps that give negative slopes. Standard practice (Wobus et al., 2006; Schwanghart & Scherler, 2014). Both elevations are kept: `z_dem` (raw) and `z` (imposed). | Smoothing, or constrained regularised smoothing (Schwanghart & Scherler, 2017). |
| 2.7 | At a confluence, the channel "path" continues up the branch with the larger drainage area. The path that reaches the outlet is the trunk. | none | Gives every basin one trunk and a set of tributaries without any manual picking. | Longest branch instead of largest area. |
| 2.9 | Optional uniform base level: channels below a chosen elevation are dropped, and every channel that crosses it becomes an outlet with its own basin. Off (0) unless set. | `basins.base_level_m` (add the line to `config.toml`) | At sea level the DEM's lowest reaches are flats that flow is routed across in straight lines with no elevation drop. They give ksn = 0 and add length to the lower end of profiles. Extracting streams only above a fixed elevation, so that base level is uniform, is the `min_elevation` option of the Topographic Analysis Kit (Forte & Whipple, 2019). Each run writes `zero_ksn_by_elevation.csv`, the share of zero-drop segments in each elevation band, as the evidence for the value chosen. | Keep sea level (0). Or mask alluvial reaches by hand. **The value is a choice for the group; report it and test at least one other value.** A coastal basin can split into several, and basins that never reach the elevation drop out; `coast_basin` in `basins.csv` records which coastal basin each belongs to. A channel left with a single node above the base level is dropped. |
| 2.8 | Knickpoints: TopoToolbox `knickpointfinder` on each trunk, tolerance 30 m. | `knickpoints.tolerance_m` | The algorithm flags convexities larger than the tolerance (Schwanghart & Scherler, 2017). 30 m is a round number above the vertical noise of SRTM-class data. **This value is a judgement call for the group**: a smaller tolerance finds more knickpoints. | Set the tolerance from the DEM's stated vertical accuracy once Logan confirms the DEM source. |

## Step 3. Steepness, concavity, flow direction (`03_metrics.py`)

| # | Decision | Setting | Why | Alternative |
|---|---|---|---|---|
| 3.1 | Reference concavity 0.45. | `ksn.theta_ref` | The most widely used value, so ksn can be compared with published numbers (Wobus et al., 2006; Kirby & Whipple, 2012). It is also what the TecDEM project used. | The regional median concavity from step 3 (reported in the run log). If it differs much from 0.45, rerun with it and compare. |
| 3.2 | ksn is the least-squares slope of elevation against chi, with reference area A0 = 1 m². | `ksn.a0_m2` | With A0 = 1 m², the chi-plot slope equals ksn in m^0.9 (Perron & Royden, 2013). Integrating avoids the noise of cell-to-cell slopes. | Slope-area intercept at fixed concavity (noisier). |
| 3.3 | Segments: each path is cut into consecutive 1 km pieces, measured up from its downstream end. A leftover piece shorter than 1 km at the channel head is dropped. | `ksn.segment_m` | Your instruction (1 km). Cutting from the downstream end puts the discarded remainder at the channel head, the least reliable part of a profile. Segments do not overlap, so each stretch of channel is counted once. | Sliding 1 km window at every node (overlapping, values not independent). |
| 3.4 | Basin ksn (`ksn`) is the slope of elevation against chi for all channel nodes of the basin. The mean and median of the basin's 1 km segments are reported next to it. | none | Defined for every basin, including those with channels shorter than 1 km. | Use `ksn_segment_mean`. The two differ: the regression gives more weight to the upper network. |
| 3.5 | Concavity method A, slope-area: channel links are grouped in bins 0.1 wide in log10(drainage area); a bin's gradient is its total drop divided by its total length; log gradient is regressed on log area. | `concavity.sa_bin_width_log10` | Log-binning is the standard way to tame slope-area scatter (Wobus et al., 2006). Total drop over total length is the mean gradient of the bin and needs no special treatment of flat cells (47% of channel cells on the test DEM have zero cell-to-cell slope). | Fixed vertical-interval slopes; trunk only. |
| 3.6 | A slope-area result is flagged usable (`theta_sa_ok`) when at least 10 bins have data, i.e. about one order of magnitude of drainage area. | `concavity.sa_min_bins` | A power-law fit over a narrow range of area is unstable (with a 5-bin minimum, values on the test DEM ranged from -0.5 to 4.5). | Any other threshold; an R² threshold. |
| 3.7 | Concavity method B, chi disorder: for each concavity from 0.05 to 1.0 in steps of 0.025, chi is computed, nodes are sorted by chi, and the disorder of the elevation sequence is measured. The concavity with least disorder is the best fit (Hergarten et al., 2016; Mudd et al., 2018). | `concavity.theta_grid` | Uses all tributaries, needs no slope calculation and no binning. | A wider or finer grid. Results at an end of the grid are flagged (`theta_chi_at_grid_end`). |
| 3.8 | Uncertainty for method B: the calculation is repeated for the trunk plus every combination of three tributaries; the median and quartiles are reported (`theta_chi_median`, `_q25`, `_q75`). Above 100 combinations, 100 are drawn at random with a fixed seed. | `concavity.chi_max_combinations`, `random_seed` | The approach of Mudd et al. (2018). The seed is combined with the basin number, so the same basin always gets the same draw. | More combinations (slower). |
| 3.9 | A chi result is flagged usable (`theta_chi_ok`) when the basin has at least three tributaries. | `concavity.chi_min_tributaries` | With fewer there are no combinations to give a spread. | none |
| 3.10 | Flow direction of a segment: compass bearing from its upstream end to its downstream end (0 = flows north, 90 = flows east). | none | "Local flow direction" at the 1 km scale used for ksn. | Bearing of each cell-to-cell link (only 8 possible values with D8). |
| 3.11 | Flow direction of a basin (`azimuth_mean`): bearing of the vector sum of all its channel links. `azimuth_strength` (0-1) says how consistently the links point that way. `trunk_azimuth` is the bearing from trunk head to outlet. | none | My reading of "local flow direction per basin": the average of the local directions. **Confirm this is what you meant.** | Use `trunk_azimuth`. |
| 3.12 | Relief = highest elevation in the basin minus the outlet elevation. | none | The usual definition of basin relief. | Local relief in a moving window. |

**Assumption behind both concavity methods:** each basin is treated as one population of channels obeying a single
power law. Where uplift rate, rock type or a migrating knickpoint varies inside a basin, a single concavity is a
description of the profile shape, not a measurement of an underlying constant. The two methods respond differently to
such variation and are not expected to agree.

## Step 4. Relationships (`04_relationships.py`)

| # | Decision | Setting | Why |
|---|---|---|---|
| 4.1 | Rank-based statistics throughout (Spearman correlation, Kruskal-Wallis, Mann-Whitney), plus medians and quartiles. | none | ksn is strongly skewed and includes zeros. Rank statistics need no transformation and no assumption of normality. |
| 4.2 | Every segment-level test is repeated at basin level. | none | Segments in one basin are not independent, which makes segment-level p-values too small. The basin-level row is the one to quote. |
| 4.3 | Easting bins 10 km wide. ksn against easting is tested two ways at basin level: Spearman rank correlation (a steady rise or fall) and Kruskal-Wallis across the bins (any difference between bins, including a hump). | `relationships.easting_bin_km` | Same block size as the earlier analysis in this repository. A rank correlation can be near zero when ksn peaks mid-way along the coast, so it cannot be the only test. |
| 4.4 | Flow direction grouped into 8 compass sectors of 45°. | `relationships.azimuth_sectors` | Enough segments per sector for stable medians. |
| 4.5 | To separate direction from location, each segment's ksn is divided by the median ksn of its easting bin before comparing sectors. | none | Direction and easting are correlated along this coast; this compares channels with their neighbours only. The same test is repeated with basin values (basin ksn divided by the median basin ksn of its easting bin), because segment-level p-values are too small. |
| 4.6 | Concavity factors: drainage area, relief, easting, mean flow direction, basin ksn, trunk knickpoint (yes/no). One test each, then one least-squares regression with all of them, predictors standardised. | none | The factor list you approved. Flow direction is circular, so it enters as its cosine and sine. Only basins flagged usable for the method are included. |
| 4.8 | Reference-concavity check: segment and basin ksn are recomputed at concavities 0.3 and 0.6, and the pattern along the coast is compared with the one at the reference value. Each set is divided by its own median first, because ksn at different concavities has different units. | `ksn.theta_sensitivity` (add to `config.toml` to change; values must be on `concavity.theta_grid`) | ksn depends on the assumed concavity, and the basins' own best-fit values (items 3.8-3.11) differ from 0.45. 0.3 and 0.6 bracket the range usually reported for bedrock rivers (Kirby & Whipple, 2012). If the pattern is the same at all three, it does not rest on that assumption. |
| 4.9 | Position along the stream: (a) median segment ksn per easting bin within fixed elevation bands (below 100, 100-300, 300-1000, above 1000 m); (b) inside each basin with at least 5 segments, the Spearman rank correlation of segment ksn with segment elevation, then a Wilcoxon signed-rank test of those per-basin values against zero. | `relationships.elevation_bands_m` (add to `config.toml` to change) | Shows whether steepness sits in lower reaches or headwaters. One value per basin keeps the test at basin level (item 4.2). **The sign of (b) depends on the reference concavity**: if the true concavity is lower than the reference, ksn rises downstream by construction, and the reverse. It is therefore reported at every concavity from 4.8. The band limits are a choice; report them. |
| 4.10 | Knickpoints: elevation and chi of each trunk knickpoint against easting (Spearman), and their elevations shown against the elevations of all trunk channel. No test for clustering at a common elevation is made. | none | Chi from a common base level is the standard coordinate for comparing knickpoint positions between basins (Perron & Royden, 2013). A formal clustering test would need assumptions about where knickpoints could occur; the histogram is left for the group to judge. Knickpoints depend on the tolerance in item 2.8. |
| 4.11 | Location against orientation in one figure: flow direction is folded to an angle of 0-90° from a single axis (195°, the value used in the earlier analysis of this manuscript), in 15° bins, separately for each whole degree of longitude. Tested at basin level with a Spearman correlation, with and without the easting correction of 4.5. | `relationships.axis_azimuth` (add to `config.toml` to change) | Matches the manuscript's proposed figure and the hypothesis it tests (steepness depending on flow direction relative to one structural trend). The eight-sector comparison in 4.4 makes no such assumption and is kept. |
| 4.7 | Rock type is not included anywhere. | none | On hold until the geological map shapefile is available. |

The script reports numbers and draws figures. It does not interpret them.

## Step 5. Validation (`05_validate_tecdem.py`)

| # | Decision | Setting | Why |
|---|---|---|---|
| 5.1 | Compare on the 22 stream traces stored in `DEM Analysis/S08E106_stream.mat`, applying the same ksn formula to TecDEM's stored profile and to the pipeline's channel nodes along the same trace. | `validation.*` | This is the only place in the repository where the hand-picked streams have coordinates. Same formula on both sides isolates differences in the data (DEM, flow routing, drainage area) from differences in the method. |
| 5.2 | A trace point matches a pipeline channel node within 100 m. Only the matched stretch is used on both sides. | `validation.snap_m` | Channel positions on two different grids differ by a few cells. |
| 5.3 | TecDEM row/column convention: the file stores the raster row in `x` and the column in `y`. | none | Verified: sampling the S08E106 tile at those positions reproduces the stored elevations (median difference 0-2 m). The other way round puts the streams in the sea. |
| 5.4 | The published Table 1 values are not joined automatically. | optional `table1_mapping.csv` | The trace numbers in the file do not correspond to the stream numbers in Table 1 (the directions do not match, and the file has 22 streams where the table has 27 for this tile). Guessing the correspondence would not be repeatable. |

## Step 6. Terrace uplift rates (`06_terraces.py`, optional)

| # | Decision | Setting | Why |
|---|---|---|---|
| 6.1 | Uplift rates and stream-mouth positions are read from `terrace_rates.csv`; nothing is read off maps by the script. | the file itself | The input is then a table you can check, correct and cite. The starter file holds the ten rates used in the earlier re-analysis and must be checked row by row. |
| 6.2 | Each mouth is matched to the largest selected coastal basin whose outlet is within 1 km. Mouths with no outlet that close are left unmatched and reported. | `terraces.snap_km` (add a `[terraces]` section to `config.toml` to change) | "Largest" keeps a small neighbouring coastal basin from being picked; 1 km is tight enough not to reach the next river. The output lists match distance and basin area for every stream. |
| 6.3 | Basin steepness is the median ksn of all 1 km segments in that coastal basin (including the parts above the base level of item 2.9), compared with uplift rate by Spearman rank correlation, at each reference concavity of 4.8. | none | A rank correlation needs no assumption about the form of the relationship, which matters with about ten points. **With so few points one stream can change the result; report n and name the streams.** |

## Sensitivity seen while testing

The pipeline was run on a mosaic of the three SRTM tiles already in this repository (S08E106-108), as a stand-in for
the combined DEM, at 30 m and at 90 m. Median segment ksn was 26.0 and 27.0; median slope-area concavity 0.53 and 0.48;
median chi-disorder concavity 0.25 and 0.24. These are test numbers, not results. They show that cell size shifts the
values somewhat and should be reported with them.

## References (check before citing)

- Flint, J.J. (1974). Stream gradient as a function of order, magnitude, and discharge. *Water Resources Research* 10, 969-973.
- Forte, A.M., Whipple, K.X. (2019). Short communication: The Topographic Analysis Kit (TAK) for TopoToolbox. *Earth Surface Dynamics* 7, 87-95.
- Hergarten, S., Robl, J., Stüwe, K. (2016). Tectonic geomorphology at small catchment sizes: extensions of the stream-power approach and the chi method. *Earth Surface Dynamics* 4, 1-9.
- Kirby, E., Whipple, K.X. (2012). Expression of active tectonics in erosional landscapes. *Journal of Structural Geology* 44, 54-75.
- Montgomery, D.R., Foufoula-Georgiou, E. (1993). Channel network source representation using digital elevation models. *Water Resources Research* 29, 3925-3934.
- Mudd, S.M., Clubb, F.J., Gailleton, B., Hurst, M.D. (2018). How concave are river channels? *Earth Surface Dynamics* 6, 505-523.
- Perron, J.T., Royden, L. (2013). An integral approach to bedrock river profile analysis. *Earth Surface Processes and Landforms* 38, 570-576.
- Schwanghart, W., Scherler, D. (2014). TopoToolbox 2 - MATLAB-based software for topographic analysis and modeling in Earth surface sciences. *Earth Surface Dynamics* 2, 1-7.
- Schwanghart, W., Scherler, D. (2017). Bumps in river profiles: uncertainty assessment and smoothing using quantile regression techniques. *Earth Surface Dynamics* 5, 821-839.
- Shahzad, F., Gloaguen, R. (2011). TecDEM: A MATLAB based toolbox for tectonic geomorphology - Part 1: Drainage network preprocessing and stream profile analysis. *Computers & Geosciences* 37, 250-260.
- Wobus, C., Whipple, K.X., Kirby, E., Snyder, N., Johnson, J., Spyropolou, K., Crosby, B., Sheehan, D. (2006). Tectonics from topography: procedures, promise, and pitfalls. *GSA Special Paper* 398, 55-74.
