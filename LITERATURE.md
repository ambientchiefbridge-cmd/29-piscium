# What was already known about 29 Piscium?

Audit on 17 December 2026. No priority claim. The source is [29 Psc in SIMBAD](https://simbad.harvard.edu/simbad/sim-id?Ident=HD+224926), HD 224926, HR 9087, HIP 145, TIC 287153570, Gaia DR3 2448177130188111232. The search included the forms 29 Psc, 29 Piscium, HD 224926, HD224926, HR 9087 and the TIC number. Frequency terms were 0.475, 0.918, 1.065, 1.983 and 2.036 cycles/day. Exact decimal searches miss rounded values, machine-readable supplements, different aliases and frequencies reported only as periods.

## Radio and bibliography follow-up

The [source audit](RADIO.md) traces Wang Sample 1 back to an upper limit. See the [screening log](catalogs/screen.csv) for abstract and first-page availability and the four original longitudinal magnetic measurements in the [1983 table](https://articles.adsabs.harvard.edu/pdf/1983ApJS...53..151B#page=5). The suspected magnetic field and radio detection cannot be treated as established.

## Frequency and classification checks

| Evidence | Finding |
|---|---|
| [Wang et al. 2024](https://doi.org/10.1051/0004-6361/202348342), [catalog](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J%2FA%2BA%2F686%2FA164&-c=0.456029+-3.027506&-c.rs=45) | [Row 1029](catalogs/Wang.tsv) explicitly lists TIC 287153570, T = 5.24229 and a period of **1.090712969 d**, or **0.91683149 cycles/day**. This lies close to C. The column allows rotation or orbital periods. The TESS data may overlap ours. No independent confirmation of the clock, its origin or its drift follows. |
| [Wraight et al.](https://arxiv.org/pdf/1110.6283#page=6) | [STEREO entry](catalogs/STEREO.tsv) in their uncertain group, 3.1604 d, blending and weak significance. It is outside the five tested frequencies. A projected speed of 67.5 ± 6.4 km/s is listed. |
| [Ghazaryan et al.](https://arxiv.org/abs/1906.06984) | [CP catalog](catalogs/CP.tsv) gives He-weak, 14,000 K, log g 3.85 and 68 km/s. [Kervella](catalogs/PMa.tsv) gives B7 III–IV. Catalog labels vary. The earlier [analysis of this photometric standard](https://doi.org/10.1086/151260) and [abundance study](https://doi.org/10.1134/S1990341307040037) predate these searches. |
| [Shi et al. SPB catalog](https://doi.org/10.3847/1538-4365/ace88c) | No match in the [new SPB table](catalogs/SPBtab.tsv) or [candidates](catalogs/SPBcat.tsv) within 45 arcseconds. The combined database query failed, so both tables were checked individually. |
| [De Smedt et al. preprint](https://arxiv.org/abs/2612.04329) and [four electronic tables](https://github.com/Mathijs-Vanrespaille/DeSmedt_2026) | No TIC match in either the catalog or the frequency file in the DR3-TESS and DR4-TESS samples (377 and 931 rows per file respectively). [Git blob hashes and counts](catalogs/spb_audit.csv) identify the queried files. Catalog and frequency tables share targets. No inference of non-pulsation follows. |
| Additional VizieR selections | No 45-arcsecond match in [Balona et al.](catalogs/Bstars.tsv), [Barraza et al.](catalogs/TESSB.tsv), [TESS Be stars](catalogs/TESSbe.tsv), [TESS variables](catalogs/TESSv.tsv), [Netopil's mCP sample](catalogs/He.tsv) or the queried [SB9 orbit catalog](catalogs/binaries.tsv). These catalogs have selection limits. |

**Priority assessment.** The near-0.918 signal has a close published counterpart. This search did not locate explicit identifications of the other four frequencies or of this specific sum relationship in the checked records. It does not establish that any of them are new.

## A possible companion flag depends on calibration

- [Kervella et al. 2019](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/A%2BA/623/A72) and [2022](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/A%2BA/657/A7/tablea1) report a Hipparcos anomaly at S/N 3.18, triggering the catalog's binary flag. The same Hipparcos epoch is reused. The Gaia DR2 and EDR3 endpoints are 1.56 and 1.14 respectively, both unflagged. EDR3 RUWE is 0.821. The anomaly is a difference in sky motion, distinct from line-of-sight motion. Mass estimates in the tables are conditional examples.
- [Brandt's cross-calibration](https://arxiv.org/abs/2105.11662) changes both offsets and uncertainties. For HIP 145, [HGCA](catalogs/HGCA.tsv) gives the Hipparcos proper motion minus the long-term motion as (+0.503, +0.350) mas/year compared with Kervella's (+1.010, +0.528). The [calculation](sky.py) uses the covariance of each coordinate pair, sums the two covariance matrices, and computes ΔμᵀΣ⁻¹Δμ. It neglects cross-epoch covariance and tiny perspective corrections. It gives 1.47 for Hipparcos and 1.368 for Gaia, the latter matching the published 1.370 within rounding. Each statistic uses two coordinates. Do not combine their probabilities because they share a long-term baseline.
- These data offer a calibration-dependent hint. They cannot decide binarity. Near-equal mass and light fractions can leave the photocenter almost stationary even if two stars are present. The spectral velocity tests target only the large accelerations implied by the period changes.

## Coverage and retrieval limits

The [retrieval script](sources.py) checks the versioned SPB files and queries VizieR around J2000 (0.45603°, −3.02751°), within 45 arcseconds except the optional Gaia query at 5 arcseconds. Each successful TSV includes the request and column definitions. Two provisional catalog IDs J/AJ/133/545 and J/A+A/642/A101 returned lookup errors and were excluded. The direct Gaia refresh timed out. The earlier [Gaia cone](catalogs/gaia0.csv) used [different cuts](catalogs/gaia0.txt). A missing variability flag cannot decide intrinsic variability.

The [SIMBAD reference list](catalogs/refs.csv) contains 234 linked bibliographic records from the earlier [TAP query](catalogs/refs.txt). The repeat TAP request timed out. These are titles and identifiers, many related to calibration. Full texts were not exhaustively searched. The [ADS object search](https://ui.adsabs.harvard.edu/search?q=object%3A%22HD%20224926%22) returned a JavaScript shell rather than a complete result set. Targeted web, article, ADS and index checks are incomplete. Failure to retrieve a source counts as missing coverage.
