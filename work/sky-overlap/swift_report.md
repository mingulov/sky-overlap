# Swift/UVOT AP Col control report

Independent reduction of the Swift/UVOT UVM2 event-mode observations of AP Col
covering the Paudel et al. 2024 (doi:10.3847/1538-4357/ad487d) NUV flares.
Pipeline: `swift_apcol.py`. Fragments: `events_swift.csv`, `coverage_swift.csv`
(schema per `README.md`, verified with `sky_overlap.py build` + `match`).

## Detection protocol (declared before any published comparison)

Committed in `swift_apcol.py` and frozen by `test_protocol_frozen` before the
cached data were compared to any published row:

* 10 s bins; 10 sky-pixel (~5 arcsec) aperture; 25-45 pixel background annulus.
* Source centroid: brightest coarse peak within 150 pixels of the
  WCS-projected catalog position, refined in an 11x11 box, per observation.
* Bins kept only with >=50% GTI overlap; livetime = overlap x DEADC header.
* Quiescent rate = per-observation median bin rate; candidate bin =
  rate > quiescent + 5 sigma (Poisson variance + 1-count floor).
* Event = >=2 consecutive candidate bins; runs merged across gaps < 60 s.
* QUALITY 0 and 256 accepted (256 = imperfect-attitude flag; photons real).
* Match rule (report only): derived onset within 300 s of a published start.

The threshold was never adjusted to match published rows. No HEASoft was
available (`command -v uvotimsum/uvotevtlc` empty); binning is pure Python on
astropy-read event lists. Image-mode files were not needed: every published
flare falls inside event-mode GTIs (see below).

## Clock

Fragments keep native Swift MET as int64 microseconds under clock label
`Swift_MET_us_since_2001-01-01T00:00:00_TT_spacecraft_uncorrected`
(MET 0 = 2001-01-01T00:00:00 TT = MJD 51910.00074287037, uncorrected
spacecraft clock). BJD(TDB) values in this report only use a geocenter
approximation (Swift orbit error up to ~2 ms, negligible vs 300 s).

## Coverage: 17.712 h over 25 obsIDs (51 GTIs)

BTJD = BJD - 2457000. December 2018 campaign: 10.176 h; December 2020: 7.536 h.

| obsID | exp h | quies c/s | centroid x,y | nev | GTIs (BTJD) |
| --- | --- | --- | --- | --- | --- |
| 00094128002 | 1.357 | 0.559 | 1927.3,1863.3 | 1 | 1473.0144-1473.0204, 1473.0810-1473.0871, 1473.1306-1473.1503, 1473.1966-1473.2121, 1473.4071-1473.4163 |
| 00094128003 | 1.097 | 0.555 | 1893.4,2058.3 | 1 | 1481.9715-1481.9892, 1482.0490-1482.0559, 1482.1158-1482.1218, 1482.2282-1482.2434 |
| 00094128004 | 0.928 | 0.682 | 1944.2,1785.2 | 2 | 1482.8251-1482.8447, 1482.9576-1482.9767 |
| 00094128005 | 1.359 | 0.493 | 1941.1,1865.0 | 0 | 1483.8207-1483.8406, 1483.9088-1483.9149, 1483.9755-1483.9808, 1484.0387-1484.0475, 1484.0852-1484.1017 |
| 00094128006 | 1.332 | 0.631 | 1930.0,1957.1 | 0 | 1484.8825-1484.9024, 1484.9491-1484.9683, 1485.0158-1485.0322 |
| 00094128007 | 1.281 | 0.682 | 1883.4,1825.9 | 2 | 1485.8201-1485.8392, 1485.8795-1485.8982, 1485.9451-1485.9607 |
| 00094128008 | 1.309 | 0.544 | 1812.2,2009.6 | 0 | 1486.9486-1486.9683, 1487.0084-1487.0267, 1487.0740-1487.0905 |
| 00094128009 | 0.853 | 0.660 | 1766.4,1835.2 | 0 | 1487.9371-1487.9565, 1488.0695-1488.0857 |
| 00094128010 | 0.660 | 1.027 | 1782.0,1712.1 | 0 | 1488.8151-1488.8273, 1488.8815-1488.8857, 1488.9377-1488.9489 |
| 00095733001 | 0.625 | 0.530 | 1868.6,1896.4 | 0 | 2189.5099-2189.5210, 2189.9018-2189.9167 |
| 00095733002 | 0.462 | 1.745 | 1954.9,1860.6 | 0 | 2189.9684-2189.9877 |
| 00095733003 | 0.401 | 3.676 | 1966.1,1880.3 | 1 | 2190.0383-2190.0550 |
| 00095733004 | 0.455 | 0.838 | 2036.0,1533.3 | 0 | 2190.1708-2190.1898 |
| 00095733005 | 0.379 | 0.722 | 1956.3,1836.7 | 0 | 2190.2379-2190.2537 |
| 00095733006 | 0.479 | 0.864 | 2015.9,1788.8 | 0 | 2190.2997-2190.3196 |
| 00095733007 | 0.474 | 0.668 | 1959.1,1768.1 | 0 | 2190.3638-2190.3835 |
| 00095733008 | 0.456 | 0.668 | 1886.1,1930.4 | 0 | 2190.4291-2190.4481 |
| 00095733009 | 0.381 | 0.733 | 2125.3,1133.8 | 0 | 2190.4989-2190.5148 |
| 00095733010 | 0.835 | 0.544 | 1868.6,1944.7 | 0 | 2190.5773-2190.5884, 2190.6277-2190.6307, 2190.6947-2190.7037, 2190.7607-2190.7724 |
| 00095733011 | 0.349 | 0.552 | 1875.6,1815.1 | 0 | 2190.8273-2190.8419 |
| 00095733012 | 0.425 | 0.682 | 1515.2,1717.9 | 1 | 2190.8950-2190.9127 |
| 00095733013 | 0.461 | 0.983 | 1783.7,2009.0 | 0 | 2190.9601-2190.9794 |
| 00095733014 | 0.461 | 0.958 | 1948.4,1837.5 | 0 | 2191.0268-2191.0460 |
| 00095733015 | 0.438 | 0.784 | 1424.9,1738.9 | 0 | 2191.0938-2191.1120 |
| 00095733016 | 0.453 | 0.842 | 1873.5,1888.5 | 0 | 2191.1595-2191.1602, 2191.1605-2191.1787 |

Note: segments 00095733009 and 00095733015 point >5 arcmin off target, so the
scope manifest's 5-arcmin query missed them; their GTIs were found to cover
published flares UV13/14/16 and both files were added (10-11 MB each).

QUALITY split varies by file (0/256 counts recorded per file, e.g. 00095733007
is 99.7% flag-256); both populations track the source and flares, so both are
accepted per the declared protocol.

## Derived events: 8 (onset/peak/end in BTJD, rates in counts/s)

| event_id | onset | peak | end | peak rate | quiescent | bins |
| --- | --- | --- | --- | --- | --- | --- |
| sw_00094128002_01 | 1473.0842 | 1473.0844 | 1473.0857 | 24.64 | 0.56 | 13 |
| sw_00094128003_01 | 1482.0537 | 1482.0539 | 1482.0545 | 8.03 | 0.56 | 7 |
| sw_00094128004_01 | 1482.8309 | 1482.8312 | 1482.8315 | 6.42 | 0.68 | 5 |
| sw_00094128004_02 | 1482.9665 | 1482.9666 | 1482.9670 | 3.70 | 0.68 | 4 |
| sw_00094128007_01 | 1485.8276 | 1485.8295 | 1485.8313 | 3.91 | 0.68 | 32 |
| sw_00094128007_02 | 1485.8322 | 1485.8341 | 1485.8351 | 3.79 | 0.68 | 25 |
| sw_00095733003_01 | 2190.0408 | 2190.0420 | 2190.0435 | 13.76 | 3.68 | 24 |
| sw_00095733012_01 | 2190.9107 | 2190.9109 | 2190.9121 | 3.19 | 0.68 | 12 |

## Comparison vs the 16 published NUV rows (reference only)

7 matches, 9 misses, 1 blend/split, 0 false matches.

Matches (derived onset minus published start): UV1 +8 s, UV3 +7 s, UV4 +17 s,
UV5 +21 s, UV7 +25 s, UV11 +229 s, UV15 +80 s. All inside the 300 s tolerance.
UV11's larger offset is expected: the flare fills most of its short
observation, inflating the median quiescent (3.68 c/s) and delaying the
5-sigma crossing; the protocol was left unchanged.

Blend/split: the 17.1-min published UV7 is recovered as two derived events
(`...07_01`, `...07_02`) separated by a 78 s sub-threshold dip (merge gap is
60 s). The second half is the pipeline's only "extra"; it is part of a
published flare, not a false match.

Misses (all 9 inside event GTIs; all small: published peak_flux <= 3.5,
amplitude <= 5.5; below the declared 5-sigma / >=2-bin sensitivity):

| published | BTJD start | host obsID / GTI | published peak_flux, duration |
| --- | --- | --- | --- |
| UV2 | 1473.2044 | 00094128002, 1473.1966-1473.2121 | 2.4, 2.9 min |
| UV6 | 1484.9602 | 00094128006, 1484.9491-1484.9683 | 2.0, 7.2 min |
| UV8 | 1485.8874 | 00094128007, 1485.8795-1485.8982 | 1.1, 2.2 min |
| UV9 | 1485.9476 | 00094128007, 1485.9451-1485.9607 | 1.8, 2.2 min |
| UV10 | 1486.9588 | 00094128008, 1486.9486-1486.9683 | 1.9, 5.0 min |
| UV12 | 2190.4401 | 00095733008, 2190.4291-2190.4481 | 1.9, 1.7 min |
| UV13 | 2190.5027 | 00095733009, 2190.4989-2190.5148 | 3.5, 1.7 min |
| UV14 | 2190.5099 | 00095733009, 2190.4989-2190.5148 | 2.8, 1.1 min |
| UV16 | 2191.1105 | 00095733015, 2191.0938-2191.1120 | 2.7, 0.55 min |

False matches: none. Every derived event coincides with a published flare.

## Data manifest (cache only; files live in work/cache/swift, not in Git)

25 files, 506,698,909 bytes total. Base URL
`https://heasarc.gsfc.nasa.gov/FTP/swift/data/obs/<month>/<obsid>/uvot/event/`;
filename `sw<obsid>um2w1po_uf.evt.gz`; month 2018_12 for 00094128002-005,
2019_01 for 00094128006-010, 2020_12 for 00095733xxx. Full manifest with URLs
is `work/cache/swift/manifest.json`.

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

## Reproduction

```
python3 -m venv work/.venv && work/.venv/bin/pip install numpy==2.3.5 astroquery
work/.venv/bin/python -B -m unittest -v            # from work/sky-overlap
work/.venv/bin/python -B -c "
import sys; sys.path.insert(0,'.');
import swift_apcol as sa
for o in sa.OBS: sa.download_obs(o['obsid'], '../cache/swift')
s = sa.run_pipeline('../cache/swift', 'events_swift.csv', 'coverage_swift.csv')
print(s['n_files'], round(s['coverage_s']/3600, 3), len(s['derived']))"
```

Environment: Python 3.14.4, NumPy 2.3.5, astroquery 0.4.12, astropy 8.0.3.
All access anonymous (HEASARC HTTPS, no registration).
