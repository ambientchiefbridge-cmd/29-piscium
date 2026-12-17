# 29 Piscium · spectroscopy and photometry

**Study 18 · 17 December 2026 · HD 224926 · HR 9087 · HIP 145 · TIC 287153570**

[Analysis plan](PLAN.md) · [Results](results/) · [Catalog audit](LITERATURE.md) · [Study 17](study/README.md) · [Data and replay](#reproduce-the-analysis)

**Status** `unvalidated-hypothesis` · Retrospective tests on 312 ESO spectra from 137 dates over 22.52 years, and the same two TESS visits as Study 17. The strongest evidence concerns two repeating patterns in the mean profiles of metal absorption lines. Their physical origin remains unresolved. There is no evidence here for an exocomet or planet, no established orbit, mode identification or discovery priority.

## Final checks before freezing this data set

- [Observed minus calculated arrival times](TIMING.md) · [Open the full diagram](oc.svg). With 2004–08 omitted, the constant-period prediction arrives 4.38 h after A and 3.64 h after B. Even the quadratic fit misses by 1.77 h and 3.58 h. Both early instruments show the effect. The 312 hashed FITS products give no evidence of a multi-hour timestamp fault. The apparent 2011 excursion rests on one date. The data do not uniquely resolve beating, changing waveforms or jumps.
- [Radio provenance and magnetic history](RADIO.md). Wang et al. list a plausible optical period in their radio-star sample. Their source for 29 Piscium is an **upper limit below 0.20 mJy at 4.885 GHz**. Four longitudinal magnetic measurements are consistent with zero. The literature screen covers all 234 titles, 133 abstracts and 73 additional first pages. Twenty-eight entries had titles only. No priority claim follows.
- The pre-TESS repeat increases the magnitude of B’s phase mismatch from 0.014–0.054 to 0.059–0.099 cycles, all negative. The worst block-sign rank is 4/128 using seven blocks. Coarse nightly medians may attenuate rapid waves on dates spanning hours. All final timing and phase estimates use the individual exposure times.

The project is frozen at this observational baseline. Further model selection needs new observations. The read-only archive in study/ documents the previous interpretation and its limitations.

## What the timing fits mean

The broader search recovers both previously selected periods. The apparent common acceleration makes a strong prediction about line velocities that fails. Two slower brightness signals can mimic the first period in short TESS visits. We cannot tell whether A is an independent oscillation, a nonlinear response, or a superposition. The 11.79-hour choice for B is better supported than either immediate daily alias. Its long-term phase is unreliable.

| Quantity | A | B |
|---|---:|---:|
| Frequency at BJD TDB 2457000, cycles/day | 1.98330870 | 2.03593020 |
| Fitted frequency slope, cycles/day² | +3.4364 × 10⁻⁸ | +2.6098 × 10⁻⁸ |
| Local period at last exposure, 8 Dec 2026 | ≈12 h 06 m 00 s | ≈11 h 47 m 15 s |
| Fitted change at reference, seconds/year | −0.276 | −0.199 |
| HARPS alone / FEROS alone, seconds/year | −0.280 / −0.400 | −0.194 / −0.377 |

Time t is measured in days from that reference epoch. Phase in cycles is ft + qt²/2, instantaneous period in seconds is 86400/(f + qt). The [Study 17 ranges](study/ranges.csv) only describe local uncertainty after choosing the peaks and quadratic law. They omit cycle ambiguity, timing errors, changes in waveform and model inadequacy. These are descriptive fits. A subsecond prediction is unjustified. The evidence for shortening is weaker than the evidence for recurrent structure.

### Searching beyond the old starting frequencies

The old [fit](study/fit.py) typically limited refinement to ±0.0001 cycles/day. [This search](cycles.py) starts without the old frequencies. It scans the weighted 44-region mean using one median per instrument and date, removing instrument offsets, then projects out the first fitted signal for the second search. Each step covers 0.1–4.15 cycles/day in increments of 0.00004 and 11 slopes from −10⁻⁷ to +10⁻⁷ in increments of 2 × 10⁻⁸. For each of six sweeps we keep 14 separated maxima from 1,113,761 grid pairs and locally optimize, jointly refitting the first signal at step two.

- [Full sample](results/broad.csv) peak partial reductions are 53.80% and 18.34% on the coarse nightly grid. One full date-sign scramble gives 9.97% and 10.22%. This single null preserves cadence and within-date shape. It cannot calibrate a false-alarm rate. Refinement of real samples uses individual exposures with date weights. The scramble is refined on nightly data. Compare only coarse powers to the null.
- With all exposures, the pair explains 61.01% in sample. Replacing B with the 7.90-hour alias still gives 60.75%. The search is sequential and finite, so it cannot exhaust all joint cycle counts. On the 98 dates before TESS Sector 42 the same neighborhoods win, with steeper slopes of +4.78 and +4.26 × 10⁻⁸.
- Every test reuses inspected observations. Even the genuinely new wavelength windows in Study 17 came from those exposures. Agreement across methods is a consistency check.

## What held up and what failed in Study 17

Scores below are 1 minus the residual sum of squares divided by a baseline sum of squares. A negative score means prediction made the error larger. The baseline is static unless another signal or nuisance term is explicitly projected out. Within-night exposure weights sum to one. Intervals are central 95% resampling ranges conditional on the analysis, with no correction for trying many models.

| Evidence | Result and limitation |
|---|---|
| [Site transfer](study/transfer.csv) | 105 La Silla dates to 32 disjoint Paranal dates, using previously selected timings and test-site centering. The 63 regions comprise 6 earlier lines, 38 other metal/blended windows, 12 helium, 4 Balmer and 3 Ca/Na controls. A alone gives 39.24% on the **mean of 38**. A+B gives 49.47%. B helps on 30/32 dates **only for this mean**, adding 10.23 points [7.51, 13.96]. |
| [Separate regions](study/line_tests.csv) | 34/38 beat a static profile, 23/38 benefit from B. Pooling separate errors gives B only +0.77 points [−0.62, +2.16] and 19/32 better dates. Original vs extra mean-profile similarities are 0.986/0.958 for A and 0.889/0.874 for B at La Silla/Paranal. Paranal phase offsets are 0.009/0.030 cycles. |
| Controls and element dependence | The two off-line controls give −5.25% and −10.85%, Ca/Na −5.22%. Only 1/12 helium windows beats static alone. Their mean gives 12.91% vs 14.01% with the fast alias. Balmer drops from 21.80% to 21.67% with B. Both [line-area variations](study/area_error.csv) include zero. Whole-line shifts and uniform depth changes explain only 18.47% and 8.07% in the profile challenge. |
| [Daily alias](study/wings.csv) | The sites have similar longitudes. B beats 7.90 hours by 0.37 points [−1.47, +2.30] on the extra mean. Unfiltered it loses 34.67% to 34.77%. The outer 35% of observing hours give +1.08 points [−2.70, +7.01] in the 44-region comparison. |
| [Era omissions](study/eras.csv) | Six eras, with the other term projected out. After dropping 2004–08 from timing fits, the 38-region mean gives A −0.54% [−14.37, +12.79], 15/34 better, and B −29.11%, 6/34. In 2024–26 B gives −4.34%, 7/16. On 20 isolated lines B gives −27.20% and −4.73% at those ends. The late ranges include zero. Positive B scores in 2013–16 and 2017–20 on the 38 also include zero. Keeping earlier timings trained on all dates hides the endpoint failures. |

The [header audit](study/headers.csv) identifies two HARPS products on 24 November 2026 whose default wavelengths shifted the profile by 83.55 km/s. Study 17 used their barycentric WAVE_AIR columns and retained all exposures. All 272 La Silla headers specify BARYCENT. ESPRESSO registration used static wavelength alignment per window. Auxiliary short exposures on shared dates add no independent epochs. The replay begins with these corrected extracts.

## Does a companion explain both changing periods?

Study 16 already compared [tied slopes and a sum constraint](study/validation.csv). This test enforces the exact shared fractional derivative and checks a separate, quantitative prediction in the spectra.

### One accelerating light source

![Line shifts by instrument and the required Doppler trend](velocity.svg)

[Regenerate the figure](figure.py) with `python figure.py`. The diagram illustrates slopes only. Zero points are arbitrary. The fitted model uses all exposures with date weights.

If both clocks are stable in the emitter's frame, the nonrelativistic Doppler prediction is q/f ≈ −a/c for both, with positive velocity receding. With q/f per day, the required radial acceleration in km/s/year is −299792.458 × 365.25 × q/f. [Tying q/f](results/motion.csv) scores 60.87% in sample vs 61.01% for independent slopes. It requires **−1.825 km/s/year**, about **41.11 km/s** over the observed span.

- [Relative velocities](results/velocity.csv) come from cross-correlating 20 isolated lines against within-instrument medians of nightly medians, after projecting out a straight continuum. We use the median shift per exposure, date weights and instrument offsets. No peak hits a search edge. The measured slope is **+0.0055 km/s/year** [−0.0170, +0.0292] over 2,000 year resamples. Fitting the two waves and annual terms gives −0.00021. Individual line slopes range from −0.051 to +0.032. The within-instrument centered velocity range is 7.00 km/s.
- HARPS alone gives +0.0052 over 21.09 years and FEROS −0.0121 over 19.07. ESPRESSO gives +0.131 [−0.114, +0.512] over only 8.04 years. The instrument samples overlap in date. There is no significant long-term slope in any of the seven subsets. These are line shifts from the same exposures, sensitive to blends, sampling and calibration. They cannot determine absolute systemic velocity.
- Injecting the required acceleration into each observed spectrum recovers an added −1.8254. Shifting static templates recovers −1.8247. Forcing the measured slope on the two clocks gives 45.38% vs 45.46% for fixed periods. **A single constant line-of-sight acceleration cannot plausibly account for the full trend** under this calibration. A smaller orbit, nonuniform acceleration, intrinsic phase changes and residual epoch effects remain possible.
- [Six era tests](results/motion_eras.csv) jointly predict the 44-region mean with instrument centering and fixed preprocessing. All five fail on the earliest 34 dates. Free slopes give −14.91%, shared −12.14%, steady −169.35%, opposite −24.18%, measured velocity −171.28%. All five help on the other five eras. Opposite slopes do best on the last 16 dates at 36.77% vs free at 31.28%. The fits use previously selected neighborhoods. These are conditional timing checks.

### Could two accelerating stars hide each other's motion?

The toy model gives the clocks opposite fractional derivatives with a magnitude ratio from ¼ to 4. The best fit lands on the ¼ boundary, scores 58.78% and implies a relative slope of 2.249 km/s/year. This is a local approximation with no Keplerian solution inferred.

If two fixed profiles contribute fractions w and 1−w of the integrated line absorption, the mixture variance contains w(1−w) times the squared velocity separation. A linear separation produces a quadratic coefficient w(1−w) times the squared relative slope, even for constant blended centroid. The [line-width check](results/widths.csv) was added after the initial plan. It measures the signed absorption variance of the 20-line mean. Each instrument has its own constant and linear trend. Only the quadratic coefficient is shared. Units are (km/s)²/year².

- Equal contributions require **1.264**. A ±95 km/s integration window gives **0.020 [−0.278, +0.308]**. Blending shifted copies of the actual mean spectra with zero separation at mid-baseline adds **1.157**. The corresponding HARPS and FEROS estimates are −0.139 and +0.262, both consistent with zero.
- Varying the fractional contribution (¼, ½, ¾), midpoint separation (−12, 0, +12 km/s) and window (80, 95, 105 km/s), injected increments exceed the upper year-resampling bound in 27/27 combinations for each of three overlapping samples. There are only three measured window choices per sample. We reuse the other measurements to vary the injection. Year draws spanning less than ten years are omitted. Limited windows, unlike lines, variable strengths, faint secondaries and nonuniform motion restrict this check. It tests the large opposite accelerations above. It leaves room for two stars with different spins.
- [Astrometry](results/sky.csv) is mixed. Kervella's Hipparcos anomaly has signal-to-noise 3.18 in both releases using the same old measurements, versus 1.56 for Gaia DR2 and 1.14 for EDR3. Brandt's cross-calibrated motions give approximate χ² of 1.47 and 1.37 for Hipparcos and Gaia respectively against the long baseline, with two coordinates each. [Catalog details](LITERATURE.md) explain why that first flag is insufficient for a detection.

## What if A is the sum of two slower oscillations?

The [slow brightness inputs](study/low_input.csv) were treated as nuisance signals in Study 17. We refit their frequencies separately in each visit within ±0.009 cycles/day, allowing A and B with timing from pre-TESS spectroscopy, and independent polynomial trends across the largest gap. Here are [the new fits](results/slow.csv) for the custom aperture with cubic trends. Amplitudes are semiamplitudes in parts per million (ppm).

| Term | Sector 42, cycles/day | ppm | Sector 70, cycles/day | ppm |
|---|---:|---:|---:|---:|
| Slow 1 | 0.475292 | 539 | 0.475501 | 214 |
| C | 0.917257 | 1,253 | 0.918241 | 935 |
| D | 1.064983 | 643 | 1.064913 | 532 |
| A at spectral timing | 1.983439 | 72 | 1.983476 | 74 |
| C+D substituted for A | 1.982240 | 72 | 1.983154 | 74 |
| B at spectral timing | ≈2.036 | 49 | ≈2.036 | 62 |

The sum and A are alternatives in this table. The visits span 23.35 and 25.45 days. After removal of all other terms, the minimum cosine between their sine/cosine subspaces is 0.9974 and 0.99986. Nearly the same brightness wave can be assigned to either term. This degeneracy is especially severe in Sector 70. The 0.475 term falls to 214 ppm in this reduction, so the three slow signals do not all stay above 530 ppm.

**A stronger test than matching frequencies.** A fixed nonlinear sum response should preserve the complex ratio K = amplitude(C+D) / [amplitude(C) × amplitude(D)] across visits, including phase. Fit K in Sector 42, measure the parents in Sector 70 and predict the sum there. A constant phase convention cancels. The [product](results/product.csv) falls to 61.7% of its old magnitude. It predicts 44.55 ppm vs 73.52 measured, a phase difference of −0.056 cycles and a required 1.65-fold rise in |K|. Nevertheless this transfer beats directly carrying A from Sector 42 at the pre-TESS clock in all 6 reduction/trend choices, by 4.64% vs 4.20% residual reduction in the example. Measuring both parents in the destination gives the product model extra local information. Neither transfer is a blind forecast. A literal instantaneous product predicts equal sum and difference amplitudes. The difference fit gives 76 and 170 ppm, ranging from 29 to 1,054 ppm across reductions and visits. Slow trends make it unreliable.

- [Residual sign tests](results/product_blocks.csv) use a linearized joint fit with 3,000 block draws per visit at 0.75, 1.5 and 2.5 days across six choices. All 18 conditional phase intervals exclude zero, 3/18 allow unchanged |K|, and 5/18 allow unchanged C frequency. C+D minus A includes zero in 2/18 settings for Sector 42 and 18/18 for Sector 70. The spectral timing is held fixed. These are correlated sensitivity tests using residuals from the direct fit. They are insufficient to establish a drift in C or a general law of nonlinear coupling.
- [Spectral test](results/parents.csv) uses three filters (none, 14 and 38 km/s) and two splits (105 La Silla to 32 Paranal dates, 98 pre-TESS to 39 later dates). Each parent scan uses 201 frequencies × 9 slopes, retaining [five peaks](results/parent_peaks.csv) per neighborhood. We compare 25 free starts, 11 exact-sum starts imposing frequency and slope addition, five starts adding only slow 1 to A+B, and a two-term baseline. Only training error selects starts.
- Both four-term models improve total prediction in all six settings, but the winner splits 3–3. At 14 km/s La Silla to Paranal scores 54.53% for A+B, 60.06% free and 57.36% with the sum imposed. Unfiltered, sum wins 44.90% to 41.05%. Adding only slow 1 worsens all six. In the [individual tests](results/marginal.csv) we project out the other three terms in the destination. At 14 km/s the free C and D intervals both include zero at Paranal. On later dates 10/12 marginal C or D transfers are negative, six with upper endpoints below zero. B reaches −24.77% for the unfiltered sum fit, with two other later-date B intervals crossing zero. Joint gains include refitting A and B, so they cannot identify either parent by themselves.

### B and the daily alternatives

The [original TESS check](study/photometry.csv) used timings informed by later spectra and gave +2.47% to +8.57%. In the [repeat](results/pretransfer.csv) spectral normalization, clipping and timing fitting use only 98 dates before Sector 42, with the last exposure at BJD 2459439.844. We still know the candidate neighborhoods and still use the earlier slow photometry inputs. Fit four B alternatives together plus A and nuisance terms in Sector 42. Carry one B waveform unchanged to Sector 70 while refitting all other components there.

| Trial | Number with positive gain | Range of squared-error reduction |
|---|---:|---:|
| 11.79 hours | 12/12 | +1.99% to +7.75% |
| 7.90 hours | 0/12 | −0.30% to −0.15% |
| 23.23 hours | 0/12 | −13.57% to −1.15% |
| 5.94 hours | 6/12 | −0.034% to +0.128% |

B's phase gaps increase in magnitude from 0.014–0.054 to 0.059–0.099 cycles (all negative). The largest [block-sign rank fraction](results/preblocks.csv) rises from 2.35% to 3.125% (4/128, seven blocks). The 192 settings are 12 fits × 4 block widths × 4 time origins. All 12 fits come from two reductions, three polynomial degrees and two harmonic choices of **one transfer**. Correlated residuals across blocks, previous choices and saturation are untreated. The [catalog magnitude](catalogs/Wang.tsv) is T = 5.24. [TESS saturation](https://heasarc.gsfc.nasa.gov/docs/tess/telescope_information.html) redistributes charge, making aperture coverage critical. Neither these fractions nor the number of reductions gives a discovery probability.

## Pulsation, rotation or two stars?

In [Study 17's shape comparison](study/challenge.csv), a fixed horizontal quadrupole (ℓ = m = 2, inclination 60°) gives 60.09%, 40.87%, 2.69% at projected speeds of 54.68, 60, 68 km/s. The corresponding three-band line-strength model gives 58.49%, 59.93%, 58.09%. The first difference is +1.59 points [−0.15, +3.19]. Unfiltered, this difference is +2.66 [0.95, 4.19]. The Gaussian width also changes from 8.37 to 6 km/s in the higher-speed cases. At 55 km/s with width 6 the quadrupole still gives 61.04%. The [abundance catalog](https://arxiv.org/abs/1906.06984) lists 68 km/s. Fixed geometry fails there. Neither that effective width nor the one from our blended mean uniquely measures rotation.

The [passive spot bound](study/shear.csv) assumed a single smooth latitude-dependent spin law, uniform mean strength, fixed frequencies and persistence. The best simultaneous allowances for 1, 3, 10, 22.5 years are 129%, 43.8%, 13.1%, 5.8%. The last becomes 11.7% with a full-cycle slip, 10.4% without filtering, or 10.6% at 68 km/s. These are conditional amplitude limits. They do not exclude year-long or replenished patterns, concentrated abundance, rigid zones, or two separate stars.

The [two-star test](results/twins.csv) uses the 20 isolated lines and learns both timings and shapes at La Silla. It transfers to the same 32 Paranal dates. Each co-centered star has independent rotation, inclination tied to a 3.4 solar-radius assumption, and three 10° Gaussian latitude bands. Both have the same line width and equivalent width before dilution. We try 3 projected speeds × 3 continuum fractions × 3 timing laws. For each wave there are 351–516 admissible belt triples per configuration, three regularizations, orders 1–8 subject to inclination, and a unit contrast ceiling. This ceiling is reached for at least one star in 16/27 cases.

| Timing treatment | Two-star score range over 9 choices | Equal light at 54.68 km/s, two stars / quadrupole |
|---|---:|---:|
| Constant rotation on both stars | 38.04–43.00% | 39.63% / 42.70% |
| Opposite apparent accelerations | 44.31–50.71% | 47.87% / 52.07% |
| Independently drifting patterns | 51.41–57.33% | 54.09% / 58.17% |

For equal light with free drift the wave advantage at 54.68 is +4.08 points [−0.19, +7.68]. At 60 the two-star score is 57.28% vs 39.32% and at 68 it is 55.55% vs 2.60%. The latter two rows relax strict steady rotation. The opposite case tests phase shapes only, omitting actual line separation, which is examined above. The flexible fits do not establish a second star. A rotating depth map can mimic much of the velocity signal. Conversely the wave fit is purely kinematic and supplies no stellar oscillation eigenfrequencies.

## Which observation would change the conclusion?

Prioritize simultaneous high-resolution spectroscopy at widely separated longitudes and unsaturated multicolor photometry. Cover several 19-day beats and repeat after a season. Freeze the timings and phase response before seeing new data. Measure the slow components, their sum and B together. A repeatable change in the product of the parents with no matching change in A would weigh against fixed coupling. Long coverage is critical because the measured separations between A and the sum are only 0.00032–0.00120 cycles/day. A few weeks cannot resolve them as nearby Fourier peaks. Independent projected rotation and magnetic-field measurements would test the geometric assumptions. Any orbit must fit the velocity, width and astrometric data together.

## Reproduce the analysis

Use Python 3.14.3. A Git clone needs Git LFS and `git lfs pull`. The standalone ZIP contains the actual arrays. Run these commands from its root, omitting the index guard outside a Git checkout.

~~~sh
python -m pip install -r requirements.txt
python guard.py
python -m unittest discover -s tests -v
python replay.py
python study/replay.py
~~~

- The [workflow](.github/workflows/replay.yml) checks LFS, file size, tests and both replays on Windows. The [root replay](replay.py) verifies the original Study 17 inventory and catalog hashes, builds 20 tables (1,515 rows) in a fresh folder with single-threaded BLAS, and compares schema, row counts, labels and numeric values to declared tolerances. The Study 17 replay recomputes 21 earlier tables and checks its HTML byte for byte. A different math library can alter local optimization or rounding. Replay establishes numerical reproducibility on supplied extracts. It cannot validate the raw reductions or physical interpretation.
- Study 17's optional extraction helper was named `aux.py`, a Windows reserved name. Its portable path is [study/extract_short.py](study/extract_short.py). Use that filename in the historical raw reconstruction command. All 56 original file contents are preserved. Only that path in the manifest changed. Root replay reverses the substitution when checking the original manifest hash. Full raw reconstruction requires the earlier calibration files described in [Study 17](study/README.md).
- [Evidence rules](AGENTS.md) apply to summaries as well as the report. [Optional queries](sources.py) use the extra requirements and write only under ignored `refresh/`. Network results may change. No network is needed to replay the science after installing the two pinned dependencies.

Based on observations from the [ESO archive](https://archive.eso.org/) with program IDs in the [manifest](study/observations.csv), [NASA TESS at MAST](https://archive.stsci.edu/missions-and-data/tess), [MIT QLP](https://archive.stsci.edu/hlsp/qlp), ESA Hipparcos and Gaia, CDS SIMBAD and VizieR. Original research code is provided under the [MIT license](LICENSE). Archive products and external catalogs retain their providers' terms.
