# Two tests of the steepness (ksn) pattern

Run on a three-tile DEM (106.4–109.0°E), 5,646 usable 2 km segments.

**Test 1 – terraces and the Garsela fault.** Each of the group's numbered
streams was assigned to its DEM drainage basin (`numbered_streams.csv`), and
basin median ksn compared with the terrace uplift rates
(`terrace_vs_ksn.csv`). Spearman rho = 0.74–0.78 (n = 10), 0.70 without
Stream 21. ksn also falls with distance from an *approximate* Garsela fault
trace (107.52E,-7.36 to 107.82E,-7.08, not digitised from a published map), but
elevation falls with it too, so that result is not diagnostic.

**Test 2 – rock type.** Rock unit was read at each segment from the group's
"Java Strata & Knickpoints Map" by colour-matching to its legend. Unit alone
explains 28% of the variance in log ksn, longitude alone 21%, both 39%. With
unit held fixed the 107.5°E bin is still 1.9x the coast-wide level (raw 2.6x).
Six of the seven units that crop out both inside and outside 107.2–107.8°E are
1.5–5x steeper inside.

Caveats: map registration is by matching drawn stream traces to the
ProfileGraphData shapefiles (about 63% of points within 4 px, ~350 m); Stream
21's basin was fixed by eye; unit labels come from colours, so look-alike
units may be mixed; segments within a basin are not independent, so p-values
are optimistic.

Scripts 05–09 expect the rendered map PNGs and shapefiles in the working
directory layout noted at the top of each script.
