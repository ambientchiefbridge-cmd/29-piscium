# Repository Guardrails (`29-piscium`)

## Exploration Policy

Compute and attention are cheap. Deep rabbit holes, exhaustive sweeps, subtle dips, and faint spectral shifts are welcome. Do not drop a lead solely because the effect size is small or narrow.

## Real-Gain Rules (Anti-Sycophancy)

The failure mode to avoid is performative progress: polishing code, thresholds, or prose to make results look stronger than the evidence supports. A crisp negative result or an explicit inconclusive result is always preferred over a contrived gain.

- **Separate exploration from validation.** Never optimize thresholds, templates, target lists, or observing nights on already-inspected data and report the result as a validated gain. Label exploratory findings `status: unvalidated-hypothesis` and keep them out of the `README.md` headline and release titles until verified on untouched data (e.g., new TESS sectors, new stars, or an independent spectrograph/reduction).
- **Do not hide behind disclaimers.** Writing "exploratory" or "we make no claim" does not authorize promoting a post-hoc result into a headline or bumping a minor version.
- **Report the full denominator and null controls.** Whenever sweeping over N templates, stars, sectors, or analysis choices, state N alongside the hit count and a matched null/control rate (upward fluctuations, time-reversed templates, or scrambled baselines).
- **Keep model comparisons identifiable.** Do not cite a holdout scheme that makes a competing model unidentifiable (e.g., omitting an entire velocity band across all exposures when testing a fixed-center blend). Pair any band holdout with exposure-blocked/time-blocked holdouts or information criteria (AIC/BIC).
- **Do not confuse determinism with truth.** `SHA256SUMS` and `python replay.py` prove deterministic replay of bundled `.npz` arrays, not physical or statistical truth.
- **Test edge cases and use standard libraries.** Add synthetic unit tests (gaps, NaNs, boundary rounding, constant flux, polarity symmetry) whenever editing preprocessing, parsing, or detection code. Use `astropy.io.fits` rather than extending hand-rolled FITS parsers.
- **Do not commit large binaries.** Never track new files over 5 MB directly in Git. Use Git LFS, Release assets, or external archive manifests.


## Required reporting

Every summary message to the user must carry forward every negative control, null or failing holdout and alternative-parameter collapse from README.md. State denominators, the unit of analysis, overlapping samples and sensitivity to fixed choices. Distinguish progress notes from findings. Never count reductions of one TESS transfer, regions of one spectrum, or repeats within a date as independent observations. A frequency match alone cannot establish a physical mode or discovery priority.

Preserve the immutable Study 17 snapshot. Keep this stellar-variability project separate from exocomet-search. Verify air versus vacuum wavelengths and the barycentric reference system before inference. Keep raw or intermediate products out of Git. Include NPZ inputs via LFS. Check tests and replay before release.

## Verification

~~~sh
python guard.py
python -m unittest discover -s tests -v
python replay.py
python study/replay.py
~~~

Adapted from [the upstream guardrails](https://github.com/ambientchiefbridge-cmd/exocomet-search/blob/main/AGENTS.md), source blob edad321af82a54bb08736f34b461851880896d0c. The detector defect list is specific to that repository.
