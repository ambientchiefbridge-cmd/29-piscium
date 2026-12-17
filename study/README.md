# 29 Piscium across 63 spectral regions

**Study 17 · 17 December 2026 · HD 224926 · HR 9087 · TIC 287153570**

[Interactive explorer](29-Piscium.html) · [Analysis plan](scope.md) · [Exposure manifest](observations.csv) · [Timing fits](ranges.csv) · [Reproduction](#reproduction)

## Assessment

The case for two stellar signals has strengthened. Both appear together in the mean of **38 additional spectral regions** selected from a static HARPS spectrum. The second signal improves the prediction on 30 of 32 Paranal nights. A wave moving across a rotating stellar surface remains the leading interpretation. Nonradial gravity modes are plausible. Neither the stellar rotation period nor a particular pulsation mode is secure. These data furnish no positive evidence of an exocomet or planet.

The new evidence comes from wavelengths and tests. We re-extracted the original 312 exposures on 137 dates. The same two NASA TESS visits supply the photometric check. The additional regions are neither independent epochs nor 38 separate discoveries. Some contain blends. The [plan](scope.md) was written after the prior studies and inspection of a static spectral stack, before the new line timing tests. Subsequent tests of the earliest and latest years, photometric alternatives and calibration are exploratory.

## Timing

| Quantity | A | B |
|---|---:|---:|
| Frequency at BJD TDB 2457000, cycles/day | 1.983308697 | 2.035930196 |
| Frequency derivative, cycles/day² | +3.43642 × 10⁻⁸ | +2.60981 × 10⁻⁸ |
| Period on 8 December 2014 | 12 h 06 m 03.57 s | 11 h 47 m 17.60 s |
| Period at the last exposure on 8 December 2026 | **12 h 06 m 00.26 s** | **11 h 47 m 15.22 s** |
| Central 95% range at the last exposure | 12:05:59.35–12:06:00.82 | 11:47:13.32–11:47:16.40 |
| Apparent period change at reference | −0.276 s/year | −0.199 s/year |
| Last period using only the 38 additional regions | 12 h 06 m 00.22 s | 11 h 47 m 15.09 s |
| Last period in Study 16 | 12 h 06 m 00.35 s | 11 h 47 m 15.31 s |

The first six rows use the mean of the original six metal lines and the 38 extra regions. The [local timing fits](timings.csv) use a quadratic phase law, f₀t + ½qt² cycles for t in days since BJD TDB 2457000. Instantaneous period is 86400/(f₀ + qt) seconds. Each velocity has its own phase offset. The beat is about 19 days. [Ranges](ranges.csv) use 700 whole-year resamples with preprocessing fixed, refitting frequencies and slopes in the selected neighborhoods. Conditional precision omits peak choice, cycle counts, changing waveform and departures from this law. The hundredths are provided to compare fits. They cannot support forecasts accurate to hundredths of a second.

**Forecast check.** For the [20 isolated lines](selection.csv), we omitted each of six eras, fitting waveforms to the other five. In the test era we allowed static offsets and a free contribution from the other wave. Using Study 16 timings, which had seen these dates, A and B each improve prediction across all six eras. With timing refitted after removing each era, A still helps six times. B helps the four middle eras but fails at both ends. B’s phase differs by about +0.25 cycles in 2004–08 and −0.18 in 2024–26 in this harder test. [Era results](eras.csv) and [date errors](era_dates.csv) show why confidence in the long-term clock should be lower than confidence that a second signal exists.

**Recent data.** With the Study 16 timing law held fixed and waveforms learned before 2024, the original six-line mean predicts 68.6% of squared variation in 2024–26, with instrument centering. On the same 11 Paranal nights the 71 s and auxiliary 18 s settings give 68.4% and 60.8%. They share dates. The phase offset for A is −0.032 and −0.027 cycles, respectively. For B it is −0.068 and −0.037. [Recent-period checks](recent.csv) compare settings and report the range from omitting one date at a time. Single-year estimates can be poorly conditioned. There is no firm evidence for a sudden disappearance or phase jump.

## What the predictions actually test

The [site comparison](transfer.csv) estimates sine and cosine amplitudes on 105 dates at La Silla. It transfers them unchanged to 32 disjoint Paranal dates at previously selected timings. The primary score is one minus pooled squared error divided by that of a static profile. Each night has total weight one. Prediction and data are centered on Paranal. Timing and signal neighborhoods were studied before the transfer test, so this measures reproducibility across lines and sites.

| Average profile | A alone | A and B | B replaced by 7.90 h |
|---|---:|---:|---:|
| 38 additional regions | 39.24% | **49.47%** | 49.10% |
| Same regions, no high-pass filter | 27.50% | 34.67% | 34.77% |
| Six original lines | 50.05% | 60.53% | 60.17% |
| All 44 metal and blended regions | 46.16% | 57.51% | 57.06% |
| Twelve helium-centered regions | 10.33% | 12.91% | 14.01% |
| Four Balmer lines | 21.80% | 21.67% | 21.93% |

- In the extra regions, B adds 10.23 percentage points to the score of the mean profile. The central 95% range is +7.51 to +13.96 points over 12,000 paired resamples of [Paranal dates](site_dates.csv). The two velocity intervals outside the lines give −5.25% and −10.85% for the pair. Nearby blends can affect these controls.
- [Scoring each region](line_tests.csv) gives a positive two-wave score for 34 of the extra 38. Adding B helps 23. When errors are pooled across separate profiles without first averaging, the gain from B is only +0.77 points, with a range of −0.62 to +2.16. A common pattern emerges better in the average. Only one of twelve helium windows improves on a static profile individually. These results limit claims about every element responding alike.
- The [complex profile shapes](phases.csv) of A in the extra and original regions have normalized similarity 0.986 at La Silla and 0.958 at Paranal. B gives 0.889 and 0.874. At Paranal the differences in phase are 0.009 and 0.030 cycles. The calculations use the inner product of the sine and cosine profiles.

### Separating daily alternatives

Ground sampling aliases occur about 1.00274 cycles/day on either side of the candidate frequency. On the 38 new windows the advantage of 11.79 over 7.90 hours is only 0.37 points, with a paired interval of −1.47 to +2.30. We also trained on central sidereal hours and [tested unusual observing times](wings.csv). For the outer 35% of nights, with A projected out and using all 44 regions, 11.79 hours wins by 1.08 points with a range of −2.70 to +7.01. Both Chilean sites have similar longitudes. See [individual dates](wings_dates.csv).

The stronger discriminator is [TESS](photometry.csv). Fit the primary and **all three secondary alternatives simultaneously** in sector 42. Transfer one trial’s coefficients to sector 70 while refitting the primary, the two competing aliases and nuisance terms freely there. In our aperture with cubic baselines the transferred 11.79-hour component reduces residual squared error by 3.86%. The 7.90 and 23.23-hour alternatives give −0.19% and −1.11%. The preferred semiamplitudes are 50.4 and 62.0 ppm.

Across two reductions, three baseline degrees and two choices about slow harmonics, 11.79 hours improves the score in all 12 analyses by 2.47–8.57%. Both alternatives worsen it in every case. These are variations on one comparison. [Residual block sign changes](phot_blocks.csv) at widths from 0.75 to 4 days and four block origins probe sensitivity to correlated noise. The largest rank fraction for the transferred 11.79-hour signal is 2.35%. These trials condition on a chosen phase, nuisance model and independent block signs. They do not account for adaptive searches, red noise across blocks, saturation or blending. They cannot establish an object probability.

## Physical tests

**Does line area change?** Twenty relatively isolated lines pass the [static cuts](selection.csv). Their mean [equivalent width variation](area.csv), integrated within 76 km/s of the line center, has semiamplitudes near 0.223% for A and 0.077% for B, relative to each line’s mean area. Resampling years at fixed timing gives [uncertainty radii](area_error.csv) of 0.297% and 0.341% in the plane of sine and cosine coefficients. Both include zero. Velocity shifts can redistribute absorption while preserving area. Continuum placement, blends and spatial cancellation limit the test. It cannot exclude a temperature or abundance effect.

**What predicts the shape?** We fitted a [mean line](mean_line.csv) to the selected HARPS regions and obtained effective projected broadening 54.68 km/s and Gaussian width 8.37 km/s. With this template, [model predictions](challenge.csv) on the Paranal dates give the following reductions in squared error. All use the Study 16 timing law.

| Model | Reference filter |
|---|---:|
| Unrestricted empirical waveforms | 61.16% |
| Shared horizontal motion, ℓ = m = 2, inclination 60° | 60.09% |
| Three independent bands changing line strength per frequency | 58.49% |
| One band changing line strength per frequency | 49.95% |
| Whole line shifts | 18.47% |
| Uniform variation in depth | 8.07% |

The difference between the shared velocity pattern and three rotating bands is +1.59 points, with a paired date range from −0.15 to +3.19. With no high-pass filter the same comparison gives 38.19% versus 35.53%, a difference of +2.66 points with a range from +0.95 to +4.19. The wave geometry came from earlier exploration. At assumed broadening of 60 and 68 km/s the fixed geometry falls to 40.9% and 2.7%, while three bands score 59.9% and 58.1%. The [abundance catalog](https://arxiv.org/abs/1906.06984) gives a projected speed of 68 km/s. Effective Gaussian and rotational widths can absorb blending and other physics. The data do not uniquely identify ℓ or m.

The [shape calculation](patterns.csv) follows the principle of [Fourier analysis of line profiles](https://arxiv.org/abs/astro-ph/0606513). It integrates a 144 × 72 disk with linear limb darkening 0.4. Horizontal velocities couple to the derivative of a local Gaussian line and strength changes to its area. Each predicted waveform is fitted at La Silla, then scored at Paranal. For display only, a separate sinusoidal reconstruction is measured at Paranal. The three-band fits allow the two frequencies to have different inclinations and unrelated contrast patterns. A physical star must accommodate both.

### Can passively drifting patches stay in phase?

A surface patch following a smooth differential rotation law stretches. A narrow latitude band can keep its phase, but its visible area may be too small to generate the observations. We tested this tradeoff using a [numerical upper estimate](shear.csv). This test applies only to persistent, passively carried variations in local absorption strength with uniform mean strength across latitudes. Chemical surface patterns and differential rotation have been studied in [other chemically peculiar B stars](https://www.aanda.org/articles/aa/pdf/2013/05/aa20951-12.pdf#page=12).

- The assumed spin frequency is ν(λ) = νeq − Δν sin²λ at latitude λ. A wave with m repeats around the star has frequency mν. Two trial latitudes and integer orders from 1 to 8 determine νeq and Δν for the measured pair at the 2014 reference. Require |Δν| ≤ 0.35νeq, νeq below 2.5 cycles/day and a geometric inclination compatible with the projected speed and [radius estimate of 3.4 solar radii](https://cygnus.astro.warwick.ac.uk/phsxfz/sdb/seds/masters/sdb-v2-000149.45-030139.0/public/). We test both signs of the shear.
- Require a ring contributing to a given pattern to accumulate no more than half a cycle of relative drift over an assumed persistence time T. Thus |mν − f| ≤ 0.5/T. This tests the neighborhood of a single dominant azimuthal order per signal. We ignore the small measured frequency slopes for this reference calculation and count every qualifying ring at full strength.
- Within the available latitudes, project each visible ring’s complex line variation onto the observed La Silla waveform. For an absorption strength that stays nonnegative, its Fourier semiamplitude cannot exceed twice its longitudinal mean. Grant this maximum at every latitude and choose each phase to add favorably. Sum absolute projections in both hemispheres, divide by the squared norm of the observed waveform and take the smaller of the two fractional projections. Maximize that smaller value across the grid. Thus a value of 0.058 means that even in the best tested configuration at least one wave falls short, reaching at most about 5.8% of its target projection.

| Assumed persistence | Best simultaneous amplitude allowance |
|---|---:|
| 1 year | 129%, no exclusion |
| 3 years | 43.8% |
| 10 years | 13.1% |
| 22.5 years | 5.8% |

The fine 1° grid tests 61,391 physical configurations with 8 latitude quadrature nodes and 128 longitudes. The 2° grid gives almost the same full-baseline result. Doubling the permitted phase slip to a full cycle raises the allowance to 11.7%. Removing the filter gives 10.4%. Adopting 68 km/s gives 10.6%.

This calculation exposes tension for a specific spot explanation. It cannot prove continuous coherence over gaps or bound every possible rotating map. The result can change with concentrated mean abundance, rotational plateaus, strong magnetic forcing, multiple harmonics, regrowth at favored longitudes, line formation physics or leakage through the sparse observation schedule. The percentages are conditional amplitude limits on a grid. They cannot be interpreted as probabilities. If the pattern lasts only a year, the calculation alone cannot reject this mechanism.

## Observations, correction and limits

- [312 source files](observations.csv) comprise 181 HARPS and 91 FEROS exposures at La Silla plus 40 ESPRESSO 71-second exposures at Paranal. We verified the original hashes before extracting the spectra. [HARPS and FEROS headers](headers.csv) give wavelength fields and reference systems. An initial version of this new extraction read the default wavelength column of two November 2026 HARPS files produced by espdr/3.3.12. Those wavelengths were in vacuum, unlike the 179 older HARPS products. This displaced the profiles by approximately 84 km/s and produced a spurious late discrepancy. We switched both to their explicit WAVE_AIR field, required barycentric air wavelengths for all 272 La Silla files and recomputed the results. Study 16 had these exposures correctly registered. No nights were discarded.
- A [registration check](registration.csv) cross-correlates the original six lines of every spectrum with the median HARPS shapes. Peak shifts lie between −5 and +2 km/s. The two corrected spectra each peak at −1 km/s. These shifts diagnose registration and cannot measure absolute velocities. We also [aligned](alignment.csv) ESPRESSO extracts with the HARPS median without time-dependent coefficients, using [standard and calibration frames](sources71.csv), [repeats](sourcesrepeat.csv) and the Study 15 public wavelength matrix. The [short integrations](sources18.csv) serve as a duplicate-exposure check only.
- Study 15 supplied the order tracing and registration approach. We resampled each window at 1 km/s and smoothed toward resolving power 32,000. Per instrument, a robust linear fit to the ratio to the median spectrum removes continuum changes in the wings. Subtract the median of nightly medians. The default subtracts Gaussian smoothing of width 14 km/s and samples every 3 km/s from −55 to +83 km/s. Training values are clipped at five robust standard deviations. Validation dates are grouped noon to noon UTC. The same preprocessing underlies the era comparisons, so they are conditional timing checks.
- [TESS sources](aperture_sources.csv), [slow brightness terms](low_input.csv) and [Study 16 timing alternatives](validation.csv) are inputs. Photometry uses a custom aperture and Quick-Look Pipeline SAP, separate polynomial trends either side of the largest gap and three slow components per sector. The extra nuisance model includes first harmonics of the two higher slow frequencies.

No new observing dates or discovery priority are claimed. The most discriminating new observations would span at least two 19-day beats with coverage well away from Chilean observing hours, simultaneous unsaturated photometry, and an independent determination of the line broadening and stellar inclination.

## Reproduction

Open **29-Piscium.html** locally or run **python replay.py** from the unpacked study folder. Replay checks all hashes, copies inputs to a temporary folder, recalculates 21 tables and compares every field and the HTML file. **python run.py** regenerates the outputs in place. Tested with Python 3.14.3, NumPy 2.5.2 and SciPy 1.18.1. Different optimizers and libraries can affect exact floating point matches.

The offline replay begins with extracted windows in release.npz, previously calibrated 18-second windows in short.npz and brightness data in light.npz. The release contains x in exposure × window × velocity order, velocity −200 to +200 km/s, lam in air angstroms, group labels, dates d, times t in BJD TDB − 2457000 and instrument numbers g in the order HARPS, FEROS, ESPRESSO. The photometry uses days from BJD 2459450 and ppm. The archive includes input provenance tables separately from recalculated results.

Optional raw extraction requires Astropy, the earlier study directories and original FITS products. In the project workspace from pass17, run the following to rebuild the input arrays. The first command requires the original ESPRESSO wavelength matrix and calibration frames alongside the compressed images.

~~~text
python study/harvest.py ../pass12/raw ../pass13/raw ../pass15/requests_cache ../pass15/study
python study/prepare.py
python study/aux.py ../pass15/study ../pass16/study
~~~

Based on observations collected at the European Southern Observatory in Chile. See the [ESO archive](https://archive.eso.org/) and individual programme IDs in the manifest. We acknowledge NASA TESS, [MAST](https://archive.stsci.edu/missions-and-data/tess), the [MIT Quick-Look Pipeline](https://archive.stsci.edu/hlsp/qlp), Astropy, NumPy and SciPy. Original code carries the [MIT license](LICENSE). Provider data and cited works retain their own terms.
