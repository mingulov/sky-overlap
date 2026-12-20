# Four searches for indirect technosignatures

Pass this brief to Dot with “Run A”, “Run B”, “Run C”, or “Run D”. For example, “Run A and B independently” selects two workers. Start only the selected searches. Do not change the ongoing radio survey in [impwaf #49](https://github.com/mingulov/impwaf/pull/49) or any other project.

## Instructions to Dot

Use one dedicated gpt-6.2-astra worker at maximum supported effort per selected search. Report an unavailable configuration. Confirm that mingulov/impwaf is private. Use a separate branch, directory and private draft PR for each selected search. Resume an existing matching PR if present. No publication, outreach or merges. Write research in English and owner updates in Russian. Check progress every 30 minutes if supported. Restart stopped workers from their last verified checkpoint when useful work remains. State any limits on supervision.

Act as a scientist who is trying to disprove an explanation. Begin by checking the literature for the closest test. Write down what the proposed mechanism would cause, what a telescope could actually see and one independent prediction. Estimate signal strength and the chance that the telescope could see both endpoints. A narrow beam aimed at a planet will generally miss Earth.

Check real file access, exposure, timing, masks and uncertainties. Before inspecting the test data, commit the prediction, controls, trial count policy and data split. Use realistic injections and run the entire selection on simulated and matched null data. Keep separate records for inadequate sensitivity, evidence against a model and unexplained observations. Do not treat an anomaly as proof of communication.

If the initial model fails, derive a different testable prediction from a specific physical constraint. Allow exploratory work on a discovery sample. Each new explanation needs fresh observations for confirmation. Never fit a separate delay to each apparent match. Keep a log of discarded hypotheses and failed replications.

Push an early substantive checkpoint. Verify the remote commit after each coherent increment. Keep STATUS.md current with UTC time, latest measurement, blocker and next test. Deliver runnable code, a compact data manifest, a figure showing the strongest alternative explanation, sensitivity estimates and a short English paper draft. Report only substantial results or blockers.

## A. Can one endpoint predict the other?

Use `research/stellar-replies`. Two sources may take turns. If the first transmission lasts longer, the next one should start later by the same amount, even when the shape and brightness differ. Test this against ordinary reflections that reproduce the earlier light curve and against independent stellar activity.

1. Start with [GJ 1245](https://arxiv.org/abs/1412.6109). Retrieve [Kepler target pixel files](https://archive.stsci.edu/missions-and-data/kepler/kepler-bulk-downloads) for KIC 8451881 in short cadence, quarters 8, 10 and 11. Both components are in the mask. Reconstruct the AC and B signals using the pixel response. Check pointing, saturation, flux leakage and the unresolved C component. Ordinary pipeline light curves cannot establish independence.
2. Model the two endpoints as stationary during a single exchange. For separation r and signed distance difference z = distance(B, Earth) − distance(A, Earth), the observed light delays are (r + z)/c and (r − z)/c. Their product is approximately (projected separation / c)² for a nearby pair at nearly the same distance. The exact geometric numerator is 4 D_A D_B sin²(θ/2). This relation assumes immediate replies and excludes processing time. Use epoch-specific astrometry and propagate errors, including plausible offsets between stars and transmitters.
3. In the first two quarters, estimate the forward delay using A ends and B starts only. Freeze the predicted reverse delay, timing windows and event definitions. Test B ends and A starts in quarter 11 without adjusting them. Count independent exchanges. Compare predictions from event starts, peaks and ends, including models with missing replies and an ordinary echo. A useful feature is a response to an unexpectedly long first event. Check how reliably the end time can be measured.
4. Preserve activity clusters, rotation, gaps and changing detection efficiency in controls. Use wrong separations, unrelated pairs, pixel injections and scrambled durations matched for amplitude and shape. Estimate what optical energy or beam pattern would be necessary. If this pair cannot support the test, select resolved pairs from [Gaia](https://zenodo.org/records/4435257) with simultaneous coverage. Require new data for confirmation.

### Synthetic check for A

The companion program `stellar_reply_demo.py` is optional. Run it with Python 3 and NumPy. It uses 683 and 605 events and 5,491 hours from the published GJ 1245 study. All event times are simulated. It assumes uninterrupted exposure, a projected light time of 4.2 hours, a forward lag of 2–9 hours and a reverse timing tolerance of ±2 minutes. These are illustrative settings. Real uncertainties can be much larger.

Of 10,000 independent point-event simulations, 9,864 contain a matching A–B–A chain. Only 430 have a chain wholly inside each half with the forward delays matching within two minutes. This last test still searches both halves and is weaker than a locked forecast.

In a second exercise, random durations span 5–35 minutes. Each positive simulation replaces 18 events with six idealized exchanges, three per half, with less than 30 seconds of jitter per leg. The following counts are simulations with a repeat out of 10,000 per row.

| Injected rule | Compare starts | Compare each end to the next start |
| --- | ---: | ---: |
| Independent events | 432 | 447 |
| Response timed from start | 10,000 | 452 |
| Response timed from end | 507 | 10,000 |

The control deliberately favors the generating rule. It shows how the choice of timestamp can hide a relationship. It does not measure the sensitivity of Kepler. Test uncertain boundaries, real cadence, incomplete exchanges and source confusion before ranking anything.

## B. Does activity resume after a predictable outage?

Use `research/planetary-link-gaps`. Assume that a direct optical link pauses when the star blocks the segment joining two planets. Some systems might buffer data and send a short burst when the path clears. Earth could see this only through unusually bright leakage, scattering or another visible by-product.

Start with TRAPPIST-1 b and c. For circular coplanar orbits, use P = 1 / |1/Pb − 1/Pc|. The duration of stellar blockage per cycle is P × [asin(Rstar/ab) + asin(Rstar/ac)] / π. Using [Agol et al.](https://ntrs.nasa.gov/api/citations/20210000129/downloads/Agol_2021_Planet._Sci._J._2_1_Refining.Trappist1.pdf) gives about 2.55 hours every 4.016 days. This is a scale estimate. Compute windows with [orbital solutions](https://github.com/ericagol/TRAPPIST1_Spitzer), transit timing variations and uncertain orbital planes. The star must sit between the two planets. An alignment seen from Earth is a different event, explored in [earlier radio work](https://arxiv.org/abs/2409.08313).

Use [K2 campaign 12](https://archive.stsci.edu/k2/trappist1/) first. The two masks, EPIC 200164267 and 246199087, share pixels. Treat them as one observation. Check which windows have pre-outage, blocked and post-outage coverage. Freeze a window and a burst statistic with simulations. Compare the rate immediately after clearance with the rate just before blockage and at shifted phases. Test flares, planetary transits, spacecraft roll, thruster events, neighboring stars and beat periods. Reject a result caused by one flare or one data gap.

Use independent visits only if they cover predictions. Inspect [JWST observations](https://arxiv.org/abs/2605.05468) and [released products](https://zenodo.org/records/16114745). Compare sensitivity by wavelength. Across pairs with different outage lengths, test whether the integrated excess scales with the interruption. Do not assume the same link hardware on all planets. If phase uncertainty or lack of light makes the test ineffective, report the measurement that would be needed.

## C. Does starlight contain a nonclassical component?

Use `research/quantum-starlight`. Start with [Hippke's proposal](https://arxiv.org/abs/2104.06446), [NIST on photon statistics](https://tf.nist.gov/general/pdf/2314.pdf) and the [Calern data release](https://doi.org/10.22000/hxRfOyGSdOgbsTJm) for Vega, Altair and Deneb. The release describes data supporting figures. Inspect the files before assuming they contain individual detection times. Check [a second Vega release](https://doi.org/10.22000/1559) for comparison.

Reproduce the observed positive photon bunching and error bars first. For light split between independent detectors, test what fraction of an ideal antibunched component could be detected after background dilution, timing jitter, finite bins and bandpass. Model detector dead time, shared electronics, afterpulsing, normalization, channel delays and the selection of bins. A smaller thermal peak alone cannot establish nonclassical light.

If only averaged histograms exist, report model-dependent sensitivity or bounds, including assumptions needed for them to be valid. Do not infer the order of pulses from a histogram. If suitable event streams exist, test a separately predicted temporal pattern in different observations, with instrument clocks and offset controls. No single dip in a correlation function proves entanglement, encoding, communication or origin.

## D. Does a transiting object seem to correct its orbit?

Use `research/orbital-feedback`. An object maintaining a schedule might show repeated changes of orbital period when accumulated phase error exceeds a stable threshold. A physical impulse changes the slope of future transit residuals. It cannot reset a past transit time.

Start with the [Holczer catalog](https://arxiv.org/abs/1606.01744) and [CDS tables](https://cdsarc.cds.unistra.fr/viz-bin/ReadMe/J/ApJS/225/9?format=html). Select objects with many precise events. Estimate the smallest detectable period change and the implied velocity change for plausible masses. Fit orbital timing on early data only. Compare a threshold rule with unseen companions, smooth drifts, resonances, stellar rotation, spots and measurement noise. Refit raw transits and inspect shape, duration and depth.

Predict the next change of slope, its sign and the times of multiple subsequent transits. Use a later season or another telescope with confirmed coverage. Explicitly simulate regression to the mean and artificial anticorrelation from differencing noisy times. If gravity, spot crossings or data reduction explain the prediction, retire the engineering interpretation and keep any useful astrophysical result.
