# Swift/UVOT AP Col pipeline and comparison report

Independent ultraviolet half of the AP Col control: UVOT event-mode
data (filter UVM2) for 25 obsIDs, GTI-based coverage, and NUV flare
events from a frozen detection protocol.

Revision note: an external review found three blocking defects in the
first version (spacecraft-clock handling, GTI/quality enforcement, and
the TESS timestamp convention). All are fixed here as documented
implementation bug fixes. The detection thresholds (10 s bins, 5
sigma, >=2 bins, 300 s match tolerance) are unchanged from the frozen
protocol; the single declared change is the centroid search radius
(150 to 40 px), forced by the demonstrated source-confusion failure
described under Astrometry.

Result: 8 derived events, 7 of 16 published NUV flares matched within
300 s, 9 small-flare sensitivity misses, 1 split-recovery extra, 0
false matches.

## Download manifest (25 event files, 506,698,909 bytes)

Anonymous HEASARC HTTPS. Manifest with URL, bytes and sha256 is
written by `download_all` to `work/cache/swift/manifest.json`
(untracked cache; reproduced 2026-12-20).

| obsID | bytes | sha256 |
| --- | --- | --- |
| 00094128002 | 37404719 | 3aa5bd6f7ccd18dea9d1be9c9d52149fd9cd44b796d2c8ca8704f70164751066 |
| 00094128003 | 31746823 | 81577de9783b1aaf6218009732b6640fb15fc7fcb1da22f7c9d36b4321ec0d8e |
| 00094128004 | 26967018 | a5f6353f840022708939d65c577c3c6805f6dd7b425bc325b8ade1b1350e1ea8 |
| 00094128005 | 39406475 | 5af6f9a8303bca54990ee1b2f6849883a23fe53ba0042239e41cb9681334dae9 |
| 00094128006 | 39295167 | 233dd24b37984cf52a2cf7b9cf08f9e5ffe845de835473b31b6b9ff0b39e7baf |
| 00094128007 | 36772704 | c58418ddcd742083595ca80bc11bb01e51453f4e104d9c097a3778ff0d563ea5 |
| 00094128008 | 38095905 | 821293738ec97176ff6e3d5fe1b72794ddcefea3e898d56307e822462a666f39 |
| 00094128009 | 26977727 | aee77ae322d09d7e86fd0c250c6a626d7f607b21811b769f736940a68d1fbd93 |
| 00094128010 | 18585894 | 2beff791f43b281fd6f15bb04fa87157ee1d4dcc3d102d1499db8f384cb4c744 |
| 00095733001 | 17621650 | b0e85c2920ff14b913756907bf39923355790ad04f922fbe10f106d7ef6c298b |
| 00095733002 | 13272794 | d1dbea384c2494fd7e7117337651ac8a37d2fe11a74250cf2cbe97dfad7671c1 |
| 00095733003 | 11297101 | df69d58bc00307a7354d0c42100671c98bc6f8d54f64264a1e1f2875dca458bd |
| 00095733004 | 13335425 | da407f8310a0a1678427555d43e33fe8a96e9271163bcdf9c646c6de2e0ab5bb |
| 00095733005 | 10831118 | 4b0c1314c7f6c7befc2f55e39f042e627418fdec57b7cd7b221cff0f20f51149 |
| 00095733006 | 13637663 | 78af71a96cdd17d2be742c4a4d63e922d8d5364d976c7059d558e35cae9dcbc2 |
| 00095733007 | 12985766 | 9b8f944d9883ba2f8586cf0314e7d95320fd93bc753759c68360e389762a8ea6 |
| 00095733008 | 12601494 | 5698fcc71a433295caa92ac8dd011f17b2c592dc9f741ea1b58aea72f425b8ef |
| 00095733009 | 10451421 | e673e70237232b7180e838b388c9423bac4228d37d9cc16ce668675ab2c85178 |
| 00095733010 | 25734566 | de4511d43745f8282e5b13cab4bf9796928937aba4be9381ae6f693156ee0b21 |
| 00095733011 | 10026564 | 6f98115847b42226c1fec72adc9ae1e6aa774379020b832ef821fa186a93ab78 |
| 00095733012 | 11721775 | 12d9b037fb8c547dcd39878dd6ffed95af08553a9053aad78020d97672a88a43 |
| 00095733013 | 12026325 | 59b0fb70df566ac9b142639611ec0913b201ac4fdb3b95eeaf5414d7e4116fdf |
| 00095733014 | 12337443 | f2789a18e11358ad3bee7abe11063043da7459e6e139fa6ef47bb0fa188d605b |
| 00095733015 | 11317805 | 90e30a825f6de43274e19adf056a436bec01aa17daa78baabe8cd466f693c445 |
| 00095733016 | 12247567 | 64317b4946f9a8efa19253f5d6baf79a22c3e8bb95f580f7f963c3c90a8d3374 |

Segments 00095733009/015 point more than 5 arcmin off target, so the
original 5-arcmin holdings query missed them; their event GTIs cover
published flares UV13/14/16 and they are included (25 obsIDs total,
not 23). No image files were needed: everything derives from the
event lists plus STDGTI extensions.

## Coverage (51 GTIs, 17.712 h)

Exposure is the merged STDGTI union per file (present in all 25
files; the reader records the GTI source and fails with a clear
error otherwise). GTI bounds below are corrected BJD minus 2457000.
Only accepted-quality photons (bits 0 and 256) inside the GTI union
enter centroiding and binning; on these files that selection keeps
100% of photons on every obsID (all photons of both qualities fall
inside the GTIs), so the enforcement fix changes no event. Flag 256
is the SDC production time-screen failure bit; the file STDGTIs
admit all photons regardless, so the pipeline's own GTI intersection
defines coverage exactly. Centroid
residuals are against the TAN-projected, proper-motion-propagated
prior (see Astrometry).

| obsID | exp h | quies c/s | centroid x,y | resid px | nev | GTIs (BTJD-2457000) |
| --- | --- | --- | --- | --- | --- | --- |
| 00094128002 | 1.357 | 0.559 | 1928.2,1863.9 | 1.7 | 1 | 1473.0142-1473.0203, 1473.0809-1473.0869, 1473.1304-1473.1501, 1473.1964-1473.2119, 1473.4069-1473.4161 |
| 00094128003 | 1.097 | 0.559 | 1893.8,2058.9 | 2.0 | 1 | 1481.9713-1481.9890, 1482.0488-1482.0557, 1482.1156-1482.1216, 1482.2280-1482.2432 |
| 00094128004 | 0.928 | 0.675 | 1944.2,1785.8 | 1.7 | 2 | 1482.8249-1482.8445, 1482.9574-1482.9765 |
| 00094128005 | 1.359 | 0.523 | 1941.1,1865.6 | 1.6 | 0 | 1483.8205-1483.8404, 1483.9086-1483.9147, 1483.9753-1483.9806, 1484.0385-1484.0473, 1484.0850-1484.1015 |
| 00094128006 | 1.332 | 0.642 | 1931.0,1957.7 | 1.8 | 0 | 1484.8823-1484.9022, 1484.9489-1484.9681, 1485.0156-1485.0320 |
| 00094128007 | 1.281 | 0.682 | 1884.2,1826.4 | 1.8 | 2 | 1485.8199-1485.8390, 1485.8793-1485.8980, 1485.9449-1485.9605 |
| 00094128008 | 1.309 | 0.533 | 1813.2,2008.8 | 1.4 | 0 | 1486.9484-1486.9681, 1487.0082-1487.0265, 1487.0738-1487.0903 |
| 00094128009 | 0.853 | 0.660 | 1766.1,1835.7 | 2.1 | 0 | 1487.9369-1487.9563, 1488.0693-1488.0855 |
| 00094128010 | 0.660 | 1.023 | 1782.0,1712.6 | 1.9 | 0 | 1488.8149-1488.8271, 1488.8813-1488.8855, 1488.9375-1488.9487 |
| 00095733001 | 0.625 | 0.530 | 1869.0,1897.6 | 1.9 | 0 | 2189.5097-2189.5208, 2189.9015-2189.9165 |
| 00095733002 | 0.462 | 1.764 | 1955.8,1861.6 | 1.7 | 0 | 2189.9682-2189.9874 |
| 00095733003 | 0.401 | 3.596 | 1968.5,1882.4 | 2.2 | 1 | 2190.0381-2190.0548 |
| 00095733004 | 0.455 | 0.845 | 2036.2,1534.8 | 2.4 | 0 | 2190.1706-2190.1895 |
| 00095733005 | 0.379 | 0.650 | 1957.9,1838.6 | 2.9 | 0 | 2190.2376-2190.2534 |
| 00095733006 | 0.479 | 0.864 | 2015.9,1790.0 | 2.2 | 0 | 2190.2994-2190.3194 |
| 00095733007 | 0.474 | 0.668 | 1959.8,1769.0 | 2.1 | 0 | 2190.3635-2190.3833 |
| 00095733008 | 0.456 | 0.660 | 1887.3,1932.0 | 2.3 | 0 | 2190.4289-2190.4479 |
| 00095733009 | 0.381 | 0.726 | 2125.7,1134.8 | 1.7 | 0 | 2190.4986-2190.5145 |
| 00095733010 | 0.835 | 0.537 | 1869.1,1946.0 | 2.1 | 0 | 2190.5771-2190.5881, 2190.6275-2190.6305, 2190.6945-2190.7034, 2190.7604-2190.7722 |
| 00095733011 | 0.349 | 0.559 | 1875.7,1815.9 | 1.9 | 0 | 2190.8271-2190.8416 |
| 00095733012 | 0.425 | 0.682 | 1515.3,1719.0 | 2.1 | 1 | 2190.8947-2190.9124 |
| 00095733013 | 0.461 | 0.983 | 1784.9,2009.9 | 1.6 | 0 | 2190.9599-2190.9791 |
| 00095733014 | 0.461 | 0.962 | 1948.1,1838.7 | 2.3 | 0 | 2191.0266-2191.0458 |
| 00095733015 | 0.438 | 0.780 | 1425.3,1740.2 | 2.5 | 0 | 2191.0935-2191.1118 |
| 00095733016 | 0.453 | 0.849 | 1873.6,1889.7 | 1.8 | 0 | 2191.1592-2191.1599, 2191.1603-2191.1784 |

## Detection protocol (frozen; thresholds unchanged)

* 10 s bins; counts in a 10 sky-pixel (~5 arcsec) aperture around the
  source centroid; background from a 25-45 pixel annulus scaled by area.
* Source centroid: brightest coarsely-binned peak within 40 pixels of
  the TAN-projected, proper-motion-propagated catalog position,
  refined in an 11x11 box.
* Only accepted-quality photons (bits 0 and 256) inside the GTI union
  enter centroiding and binning.
* Bins kept only with >=50% GTI overlap; livetime = overlap x DEADC header.
* Quiescent rate q = median bin rate over the observation.
* Candidate bin: rate > q + 5*sigma, sigma from Poisson variance of
  the expected quiescent + background counts with a 1-count variance floor.
* Event: >=2 consecutive candidate bins; runs merged across gaps < 60 s.
* Comparison to published rows (report only): a derived event matches
  a published row when onsets agree within 300 s. This tolerance is
  fixed here, before any comparison.

Implementation-bug-fix record (post-freeze changes, none driven by
the published comparison): (1) clock conversion now applies the
per-file UTCFINIT correction instead of treating raw MET as TT;
(2) photon selection enforces the declared quality set and GTI
intersection; (3) the centroid prior uses a real TAN projection with
Gaia proper motion; (4) the centroid search radius changed 150 to 40
px after the improved prior exposed a neighbor-confusion failure (see
Astrometry). Threshold values are untouched; `test_protocol_frozen`
pins every one.

## Derived events (8)

Times are corrected BJD minus 2457000. Against the first (buggy)
reduction the same 8 events appear; onsets moved -17 s (2018 files)
and -21 s (2020 files) with the clock correction, and 2 of 24 event
boundaries moved by whole bins under sub-pixel aperture shifts
(004_01 end +40 s, UV11 onset -10 s). Classifications below are
unchanged.

| event | onset | peak | end | peak c/s | bins | quies c/s |
| --- | --- | --- | --- | --- | --- | --- |
| sw_00094128002_01 | 1473.08399 | 1473.08416 | 1473.08550 | 24.62 | 13 | 0.559 |
| sw_00094128003_01 | 1482.05348 | 1482.05366 | 1482.05430 | 8.03 | 7 | 0.559 |
| sw_00094128004_01 | 1482.83070 | 1482.83099 | 1482.83174 | 6.42 | 9 | 0.675 |
| sw_00094128004_02 | 1482.96635 | 1482.96640 | 1482.96681 | 3.71 | 4 | 0.675 |
| sw_00094128007_01 | 1485.82739 | 1485.82930 | 1485.83109 | 3.92 | 32 | 0.682 |
| sw_00094128007_02 | 1485.83202 | 1485.83393 | 1485.83491 | 3.89 | 25 | 0.682 |
| sw_00095733003_01 | 2190.04039 | 2190.04172 | 2190.04328 | 13.98 | 25 | 3.596 |
| sw_00095733012_01 | 2190.91048 | 2190.91066 | 2190.91187 | 3.19 | 12 | 0.682 |

## Comparison to published NUV rows (7/16)

Derived onset minus published start, in seconds:

| derived | published | offset s |
| --- | --- | --- |
| sw_00094128002_01 | UV1 | -9 |
| sw_00094128003_01 | UV3 | -10 |
| sw_00094128004_01 | UV4 | 0 |
| sw_00094128004_02 | UV5 | +4 |
| sw_00094128007_01 | UV7 | +8 |
| sw_00095733003_01 | UV11 | +198 |
| sw_00095733012_01 | UV15 | +59 |

Misses (9): UV2, UV6, UV8, UV9, UV10, UV12, UV13, UV14, UV16. All
nine fall inside GTIs and are sensitivity misses: they are the
smaller published flares (see amplitudes in
`reference/paudel_apcol_nuv.csv`) and never reach 5 sigma in 10 s
bins. Extra (1): sw_00094128007_02 is a split recovery of the long
UV7 complex (the run bridges a sub-threshold dip the published
reduction joins). False matches: 0.

## Clock validation

Fragments keep raw uncorrected spacecraft MET ticks under the clock
label `Swift_MET_us_since_2001-01-01T00:00:00_UTC_spacecraft_uncalibrated`
(MET 0 is 2001-01-01 UTC, not TT). All comparisons convert with the
per-file UTCFINIT correction (MJD(UTC) = MJDREFI + (MET + UTCFINIT) /
86400), exact UTC to TDB conversion, and a geocenter barycentric
term. Two independent checks bound the error:

* Per-file UTCFINIT agrees with the mission CALDB clock file
  `swclockcor20041120v175.fits` (sha256
  `db12516f809eceab507b6e2849be5f17e1557b46d1f4fd9a154e6390bb76a7dd`,
  cached, 10 us accuracy) to 0.11 ms worst case across all 25 files.
  In-file UTCF drift is ~5 ms/day, so total clock error is a few ms
  against the 300 s tolerance.
* The SDC-written DATE-OBS/DATE-END keywords apply leap seconds only
  and sit ~17-21 s off the corrected scale uniformly; they are
  documented here and not used. The first reduction's TT-direct
  conversion was +17 s (2018) / +21 s (2020) high.

## Astrometry

The catalog prior (J2000) is propagated with the Gaia DR3 proper
motion (25.79, 343.02 mas/yr) and projected with a real TAN WCS.
Residuals against measured centroids are 1.4-2.9 px on all 25 files;
the test suite fails above 50 px. Shrinking the search radius from
150 to 40 px was forced, not tuned: with the improved prior two
files (00094128005, 00094128008) flipped to a comparably bright
neighbor ~140 px away whose coarse bin won by binning luck. The 40
px radius (3.5x the worst demonstrated residual) admits AP Col and
excludes the neighbor on every file; centroids agree with the
linear-prior run to 3.15 px worst case (median 1.19 px).

## Fragments

`events_swift.csv` (24 rows: 8 events x onset/peak/end) and
`coverage_swift.csv` (153 rows) match the builder schema in
README.md. `events_swift_bjd.csv` (8 rows) carries the corrected
onset/peak/end BJDs plus per-file UTCFINIT used for the published
comparison and the joint windows.

## Reproduce (from work/sky-overlap)

```bash
../.venv/bin/python -B -c "import swift_apcol as sa; sa.download_all('../cache/swift')"
../.venv/bin/python -B -c "import swift_apcol as sa; print(sa.run_pipeline('../cache/swift', 'events_swift.csv', 'coverage_swift.csv'))"
../.venv/bin/python -B -m unittest test_swift_apcol
```

## Suite

80 tests OK on the venv interpreter (11 pre-existing + 21 TESS +
42 Swift + 6 joint); stock python3 runs the same 80 with 63
passed and 17 astropy-gated skips (5 TESS + 11 Swift + 1 joint).
