# Local plan for testing links between astronomical observations

**First objective.** Given a physical prediction, find every observation that could have tested it. Then measure what happened inside the predicted windows and in matched controls. A second hypothesis must be able to reuse the same data without downloading or decoding it again.

**First local job.** Reproduce the AP Col optical and ultraviolet control from the original observations. Then use the same machinery to test the predicted loss and recovery of a direct path between TRAPPIST-1 b and c. Run the GJ 1245 study independently after validating that the two sources can be separated. The attached prototype exercises the indexing step with small inputs. The work below includes the remaining scientific pipeline.

## 1. Divide the work

| Location | Responsibility | Hand-off |
| --- | --- | --- |
| Dot | Check literature, propose a mechanism and a competing natural model, identify datasets and define blinded tests. | A short protocol, source IDs, query windows and a reproducible manifest. |
| Local Linux machine | Download once, keep the cache, correct timestamps, build indices, run injections, alternative models and randomized controls. | Quality reports, small result tables, plots and exact reconstruction commands. |
| Separate validation | Check the most interesting prediction using independent observations or software. | State what was predicted, which data were hidden and what changed the conclusion. |

Keep the existing radio study in [PR 49](https://github.com/mingulov/impwaf/pull/49) separate. If work goes into the private impwaf repo, use a new branch and directory. Keep source archives, decompressed blocks and generated indices outside Git. A local checkout and a local cache are sufficient to start. Never send proprietary observations or publish results without the owner's instruction.

On a Ryzen 7 7940HS or a comparable Linux machine, begin with CPU, NumPy and an SSD. Measure usable disk, memory pressure and throughput first. For a 16 GB host, try two workers and a combined working set around 6–8 GB. Adjust after measuring. Avoid multiplying Python workers by native math-library threads. Consider Rust or C++ for a specific measured bottleneck. A GPU is most promising for many dense transforms with reused inputs.

## 2. Store the observation and its meaning

| Layer | Format to start with | Purpose |
| --- | --- | --- |
| Original | Native FITS, HDF5, filterbank or event lists | Reconstruct the measurement. Cache ranges when the archive supports them. Record URL, product version, byte intervals and checksums for what was actually fetched. |
| Catalog | Partitioned Parquet with DuckDB for local queries | Search columns by target, instrument, time, coverage, quality and band. Start from coarse partitions by survey and observing season. Sort within files by target and time. Avoid millions of tiny files. |
| Search cache | Sorted contiguous arrays in read-only memory-mapped NPY files | Use signed integer timestamps and compact row IDs. Rebuild if the source manifest, calibration or event definition changes. |
| Dense measurements | Native chunks first. Add Zarr only for repeatedly expensive slices. | Keep flux, uncertainty, quality, frequency and polarization together. Choose chunk dimensions from measured access patterns. |
| Evidence | JSON manifest, Parquet results, plots and small native cutouts | Preserve exact inputs, software versions, exclusions, family of trials, random seeds and raw-data references. |

An example from the [16 stellar file headers](https://github.com/mingulov/impwaf/blob/95c585e133ea0304dd62197a15d33f2df7446e50/research/seti-discovery/results/stellar_headers.json) illustrates the cache decision. Eight on-target scans and eight reference scans point to 248,862,716,600 bytes of files. The planned 65,536-channel arrays occupy 64 MiB uncompressed in total. Each listed HDF5 chunk spans 1,048,576 channels. Measure bytes transferred and decoded separately from the retained array size. Keep margins needed for the planned drift and calibration range. A retained band cannot answer questions about discarded frequencies.

### Tables for the first implementation

- **Sources and associations.** Keep catalog IDs, coordinates, reference epoch, proper motion, parallax and uncertainties. Retain all plausible matches in crowded fields. Treat moving objects using time- and observatory-specific ephemerides. A system, a component and a pointing are distinct entities.
- **Observations.** Store instrument, detector, station or spacecraft, product, parent exposure, processing history, sky footprint, band, cadence, native time reference, units and sensitivity. Several reductions of the same pixels share one parent.
- **Usable intervals.** Store start and stop of valid coverage, dead time, masks, relevant passband and detection threshold. A gap, an unsuitable band and a measured zero are three different results.
- **Events.** Keep onset, peak, end, uncertainty of each mark, amplitude, local noise, quality, band and a pointer back to the original measurement. Mark censored ends explicitly. Preserve radio frequency drift and optical color as additional fields. Never replace the underlying time series with thresholded events alone.
- **Predictions.** Give every hypothesis a version, a list of required streams, a common query ID, one or more windows per stream, uncertainty model, target geometry, expected sign, data split and controls. Windows can differ between instruments. A shared ID links them.
- **Results.** Record every eligible prediction, every omission reason and all contributing events. Flag reused events and shared instruments before computing any significance.

Retain raw time exactly. Record scale, origin, observatory, timestamp convention and calibration. For fixed stars, build a direction-specific barycentric time axis only after checking what the product already includes. For Solar System targets, use the correct moving-body model. A local int64 number of microseconds from an explicit epoch is adequate for the minute-scale pilots. It cannot represent picosecond statistics. Keep quantum-optics time tags in native ticks with a separate epoch, clock and detector calibration per block. A correlation histogram cannot recover the original sequence.

## 3. Choose the algorithm from the prediction

| Question | First algorithm | Main control |
| --- | --- | --- |
| Did a second detector see anything near the predicted time? | Preselect by footprint, band and usable coverage. Count starts with two binary searches per sorted stream. A sweep can handle large, ordered batches. | Compare with direct integer masks and random shifted windows. Count windows without observations separately. |
| Do two sources take turns? | Use a forward delay fitted on training data. Compute the reverse delay from projected separation. Range-query only the feasible next events. | Compare start, peak and end timing, ordinary echoes, duration shuffles and false source pairs. |
| Is the effect individually too weak to see? | Align the raw residuals to predicted times, then stack with uncertainty weights. Retain per-visit estimates. | Repeat with wrong phases and leave one observing visit out. Check that detrending preserves injected signals. |
| Is a dense delay scan justified? | For regularly sampled data, compute masked, zero-padded cross-correlations. Recompute overlap, means and variances at each lag. For irregular data use event windows or discrete lag bins. | Check selected lags by direct computation. Do not interpolate across gaps. |
| Does activity stop and return on a schedule? | Model event rates with observable exposure as the denominator. Compare blocked, recovery and matched open-path windows. | Preserve observing cadence, stellar rotation, spacecraft systematics and ordinary transits. |
| Does a radio feature follow a physical trajectory? | Use a small native time-frequency cutout and integrate along the predicted drift. Keep independent reference beams. | Measure recovery after injecting tracks through the full filter and candidate selection. |

For N starts and M sparse prediction windows in one stream, sorting costs O(N log N) once. A count query costs O(M log N). Listing K matching pairs adds O(K). Avoid producing an N by M array. Use compact counts first, then recover original measurements for the small set that survives.

### The experiment that combines different data

Use ultraviolet flare times as natural triggers, optical light curves to estimate the flare shape and time-dependent radio spectra as a possible third measurement. Combine these with independent geometry and exposure records. A shared flare can naturally cause all three. Fit a natural multi-band flare model first. Test whether a repeated residual occurs only at delays predicted by geometry. If the delay changes with orbital phase, shift each visit by its own prediction before stacking.

A lack of simultaneous observations rules out an event-by-event comparison. For data taken years apart, a different experiment can test reproducibility at a known orbital phase if the propagated ephemeris remains accurate. Report these as separate results.

## 4. Local work in order

1. **Verify the kit.** Run the README commands. Check the known AP Col counterparts, rejection of mismatched clocks and the artificial coverage gaps. If a local checkout of PR 49 is available, run the optional geometry check. One optical timestamp falls inside a nominal December radio scan. Its nearest recorded beam center lies 10.244° from the predicted target at mid-scan. Flag this for exclusion from a same-direction test.
2. **Make the AP Col control independent.** Retrieve actual [TESS](https://archive.stsci.edu/missions-and-data/tess) and [Swift](https://heasarc.gsfc.nasa.gov/) exposures from [Paudel et al.](https://doi.org/10.3847/1538-4357/ad487d). Build coverage from observation and quality data, derive events separately in each band and compare against the published pairs. Report misses, blends and false matches. The supplied four-row optical list was selected for known counterparts. It cannot estimate a rate or discovery significance.
3. **Choose a campaign by real coverage.** For [TRAPPIST-1 K2](https://archive.stsci.edu/k2/trappist1/), predict the times when the star blocks the segment between planets b and c. Check [orbital uncertainties](https://github.com/ericagol/TRAPPIST1_Spitzer) and how many clearances are observable before opening flux data. For [GJ 1245](https://arxiv.org/abs/1412.6109), validate the pixel separation and timing precision first. Choose the campaign with greater measured recovery at physically plausible brightness. Preserve independent confirmation data.
4. **Freeze the analysis.** Define the discovery and validation visits, detection threshold, window widths, control offsets, minimum sensitivity and the complete search family. A file hash ties the protocol to the run. Inject events into pixels or spectra as well as derived tables. Compare detection efficiency before and after each processing step.
5. **Test significance.** Use block shifts, matched stars, wrong separations, neighboring pixels and local instrument time controls. Preserve observing gaps and activity clusters. Repeat all tuning within null experiments when necessary. Use the maximum statistic over searched hypotheses, lags and targets, and report the resolution of the null simulations. Evaluate the held-out prediction once. A surviving case needs fresh data and an independent reproduction.
6. **Profile and expand.** Log transfer, decoding, sorting, candidate counts, kernel time, peak RSS and disk bytes. Benchmark cold and warm runs with identical outputs. Scale only the expensive stage. Add an adapter for another survey only when it increases usable exposure or tests an independent prediction.

**Completion test.** A new hypothesis can be run from a small prediction table with a declared time frame. The output shows eligible exposure, exclusions, calibration recovery, false-alarm controls and links to the original samples. A repeat run reuses the same cache and produces identical candidate IDs.

## 5. Instructions for a local coding agent

> Work locally on the first independent cross-instrument control in this plan. Keep PR 49 untouched. Start with the supplied tests, then implement original TESS and Swift ingestion for AP Col and an explicit coverage report. Preserve native timestamps and verify time conversion with independently known pairs. Run an end-to-end injection with real gaps. Benchmark the existing implementation before choosing a faster backend. If the archive is unavailable, complete the adapters and offline tests and report the exact missing data. Keep raw data out of Git. Continue to the most testable orbital or binary hypothesis once its coverage and sensitivity have been measured. Keep a reproducible record of rejected explanations.

### Technical references

[Astropy time and light travel](https://docs.astropy.org/en/stable/time/) · [Parquet queries in DuckDB](https://duckdb.org/docs/stable/data/parquet/overview) · [NumPy memory maps](https://numpy.org/doc/stable/reference/generated/numpy.lib.format.open_memmap.html) · [Sorted lookups](https://numpy.org/doc/stable/reference/generated/numpy.searchsorted.html) · [Zarr chunk layout](https://zarr.readthedocs.io/en/stable/user-guide/performance/)
