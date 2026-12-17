# Arrival times of the two spectral patterns

**Status** `unvalidated-hypothesis` · 17 December 2026 · 312 spectra, 137 dates, 23 calendar years. These are phase measurements of changing line profiles. No transit or individually timed pulse is assumed.

![Observed minus calculated arrival times by year and omitted era, with uncertainty ranges](oc.svg)

[Date and instrument estimates](results/oc_dates.csv) · [Annual fits](results/oc_years.csv) · [Omitted eras](results/oc_eras.csv) · [Clock checks](results/clock.csv)

## How to read the figure

Positive O−C means the pattern arrived later than predicted. Each delay is a phase on the nearest cycle, in hours. Adding an integer number of cycles gives the same observation. Lines do not connect points across gaps.

The upper two panels hold the full-sample quadratic frequencies and derivatives fixed. For each plotted year, the velocity profiles and instrument constants are learned from all other years. The small dots are separate fits for each instrument-date, including two dates observed by both La Silla instruments. Each annual point is a joint fit to the year's spectra at their original times with weight one per date. It is placed at the year's midpoint for readability. Only the lower panel refits timing outside each omitted era. **Each pair there uses a different ephemeris.** Its sequence is not a trajectory.

[The estimator](oc.py) fits both signals together using their different shapes across 47 velocity bins of the mean of 44 metal or blended regions. For each waveform s sin φ + c cos φ, its positive-delay quadrature is c sin φ − s cos φ. Fit their coefficients x and y across the test data, giving amplitude ratio |x + iy| and lag atan2(y,x)/(2π) in cycles. Divide by the local frequency at the weighted mean epoch and multiply by 24. This avoids assigning a peak to a single nearly instantaneous spectrum. It depends on waveform stability and can be biased by evolving shapes or weak, overlapping components.

The intervals use 2,000 resamples of complete test dates, retaining both instruments on shared dates. They describe sensitivity to those dates with timings, normalization, templates and clipping fixed. They omit training uncertainty and alias selection. The intervals use the circular displacement relative to the estimate. Very wide ranges can extend past the displayed nearest cycle. No range is calculated for a single date or two dates. Open circles also flag amplitudes below half of the training template. No flagged epoch is discarded.

## Is there a timing jump?

- The first three years have small residuals against the all-data quadratic fit. The striking 2011 offset (+4.34 hours in A, −4.25 in B) comes from **one date**. In 2010 and 2013 the B amplitudes are only 0.28 and 0.35 of the template. In 2018 A falls to 0.19. These phases cannot locate a discontinuity.
- A tends to be late in 2012–16, early in parts of 2019–23 and late again in 2024–26. B is more scattered. Both come in about 0.55 hours late in 2026, based on four dates. No repeated beat cycle, secure jump or uniquely smooth law follows from this pattern.
- With the entire earliest era omitted, even the refitted quadratic law has appreciable errors. In the latest era the signs reverse. This is important evidence against precise extrapolation. Template changes, unresolved modes and long-term phase evolution remain possible.

| Training excludes | Dates tested | A lag, hours | B lag, hours |
|---|---:|---:|---:|
| 2004–08 | 34 | −1.77 [−1.99, −1.56] | −3.58 [−4.06, −3.06] |
| 2009–12 | 10 | +0.31 [+0.03, +0.60] | +0.65 [+0.13, +1.05] |
| 2013–16 | 21 | +0.60 [+0.31, +0.94] | +0.91 [−0.17, +1.62] |
| 2017–20 | 30 | −0.43 [−0.68, −0.21] | −0.36 [−1.18, +0.67] |
| 2021–23 | 26 | −0.37 [−0.61, −0.10] | −1.00 [−1.58, −0.40] |
| 2024–26 | 16 | +1.29 [+1.04, +1.55] | +2.26 [+1.21, +3.03] |

**Fixed-period check.** A squared-error reduction of −169% does not imply a particular phase. Directly fitting the lags of the 85 early spectra against the fixed-period law trained on 2009–26 gives −4.38 and −3.64 hours, or −0.362 and −0.309 cycles. Templates include instrument constants learned on the training years, whereas the earlier predictive scores recentered the test data. The two statistics answer different questions.

| Early subset | Fixed A / B, hours | Quadratic A / B, hours |
|---|---:|---:|
| 9 HARPS dates, 20 spectra | −3.91 / −3.98 | −1.66 / −3.52 |
| 26 FEROS dates, 65 spectra | −4.55 / −3.88 | −1.81 / −3.69 |

One date is shared. The detailed ranges in the CSV are broad, especially for the fixed HARPS B phase. Both instruments show early arrivals. A single erroneous FEROS time offset cannot explain this pattern. A clock error would also tend to shift both waveforms by the same time, unlike the early quadratic residuals.

## Timestamp and velocity cross-checks

[Header extraction](clockaudit.py) verified the SHA-256 digest of each of the [312 ESO products](study/observations.csv). The [timing inputs](catalogs/header_times.csv) retain a small selection of timestamps, telescope locations and derived checks. From DATE-OBS in UTC and half EXPTIME, Astropy recomputes the TDB barycentric midpoint at the header location for the fixed J2000 target position using its built-in ephemeris and offline Earth orientation tables. The small numerical differences measure consistency with the saved computation. They say little about absolute shutter accuracy.

- All 312 recomputed times agree within 0.002 s. Start times agree with MJD-OBS within 0.002 s and the timestamp in the parent filename or raw product ID within 0.002 s. The 272 available MJD-END intervals match exposure durations within 0.001 s. File-derived time fields can share an upstream clock.
- Among 65 early FEROS exposures the worst apparent sidereal-time discrepancy is 98.92 s and the largest airmass difference is 0.0039. Across all products the maxima are 251.84 s and 0.0129, both for FEROS on the observing night of 7 November 2022. The sidereal header may have a different recording instant. The 179 legacy HARPS pipeline BJD entries differ by −77.67 to −57.99 s relative to our BJD TDB. We do not assign an exact time convention to that field. None of these checks suggests an hours-long error. A common upstream fault cannot be excluded from headers alone.
- Median compression in the earlier coarse search could smear a short signal. The longest observing date spans 5.27 h. Final frequency refinement and this phase diagnostic retain individual exposure times.
- Constant acceleration predicts a 41.11 km/s radial change. The 7.00 km/s centered range and the two long overlapping instrument baselines also disfavor a monotonic orbit that traverses a similar velocity range **during sampled intervals**. Centering by instrument loses absolute offsets. The quadratic timing fit does not require every nonuniform orbit to have exactly those endpoint velocities. Neither a universal exclusion nor an acceleration significance from dividing by a near-zero point estimate is warranted.

## Reproduction

The root replay recalculates delay and clock tables. To regenerate the optional header extract from locally available ESO products, install the extra requirements and make gzip available for the compressed ESPRESSO images. Pass the source directories to `python clockaudit.py`. The helper accepts product IDs with colons replaced by underscores and the suffix .fits, checks each digest, and writes to the ignored refresh directory. The plot is generated with `python phaseplot.py`. The signed phase and wrap convention have synthetic regression tests.
