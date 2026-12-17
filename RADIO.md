# Was 29 Piscium detected at radio wavelengths?

**The entry used by Wang is a nondetection.** The identification is secure. The original observation sets an upper limit of **0.20 mJy at 4.885 GHz**. The 1.090712969-day period comes from optical TESS photometry. There is no detected radio period in this evidence.

## Follow the observation

1. [Wang et al. 2024, §2.1](https://doi.org/10.1051/0004-6361/202348342) defines Sample 1 by matching TESS targets within 2 arcseconds to Wendker's 3,699 entries. The 146 stars from newer untargeted surveys form a separate parent list for Sample 2. [Wang row 1029](catalogs/Wang.tsv) has TIC 287153570, Sample 1, T = 5.24229. Its 0.014 arcsecond separation is from our search coordinate to the listed optical position. This is not a measured radio centroid.
2. [Wendker VIII/99](https://vizier.cfa.harvard.edu/ftp/cats/VIII/99/ReadMe) combines detections and limits. The [position table](catalogs/wendker.tsv) identifies number 3697 as 29 Psc and HR 9087, within 1.263 arcseconds of the search center using the catalog's B1950 conversion. Det is blank. The numeric count of one in Nr could mislead when viewed alone. The [flux record](catalogs/wendker3697.txt) in [catalog.txt.gz](https://vizier.cfa.harvard.edu/ftp/cats/VIII/99/catalog.txt.gz) lists HD 224926 and a single entry at 4885 MHz with a less-than sign. [Reference 616](https://vizier.cfa.harvard.edu/ftp/cats/VIII/99/refs.dat) is Drake et al. 1987.
3. In [Drake et al. 1987, p. 903](https://articles.adsabs.harvard.edu/pdf/1987ApJ...322..902D#page=2), the 29 Psc row gives <0.20 mJy at 6 cm. [Linsky et al. 1992, p. 346](https://articles.adsabs.harvard.edu/pdf/1992ApJ...393..341L#page=6) and [Drake et al. 1994, p. 2205](https://articles.adsabs.harvard.edu/pdf/1994AJ....108.2203D#page=3) list the same limit. We checked the printed symbols. Do not count these citations as three independent observations.
4. The [NVSS](catalogs/NVSS.tsv) and [FIRST](catalogs/FIRST.tsv) catalog cones returned no row within 90 arcseconds. Survey coverage, epoch and sensitivity differ. These empty queries provide no new local flux limits. This audit tests the provenance of the Wang entry. Fainter, intermittent or other-frequency emission remains possible.

## Magnetic and photometric history

[Borra, Landstreet & Thompson 1983, measurement table](https://articles.adsabs.harvard.edu/pdf/1983ApJS...53..151B#page=5) gives four signed longitudinal field measurements in gauss, +45 ± 235, −70 ± 140, +20 ± 140 and −40 ± 140. The [authors' discussion of HD 224926](https://articles.adsabs.harvard.edu/pdf/1983ApJS...53..151B#page=13) finds no evidence for a field. Longitudinal observations depend on viewing geometry, surface cancellation and rotation phase. No general upper bound on the total surface field follows.

- [Bychkov 2003](catalogs/Bychkov03.tsv), [Bychkov 2009](catalogs/Bychkov09.tsv) and [Rustem et al. 2023](catalogs/Rustem23.tsv) carry the same four measurements. Their quadratic field is about 47 G with rms measurement error 169 G and χ²/n ≈ 0.097. [Rustem's table](https://www.raa-journal.org/issues/all/2023/v23n9/202308/P020240930459138749773.pdf#page=33) identifies 1983 as the measurement year. The [2019 catalog](catalogs/Glagolevskij19.tsv) leaves its average surface field column blank. The [2007 abundance study](https://doi.org/10.1134/S1990341307040037) groups the star with weak effective fields below 100 G. Such classifications provide no new significant detection.
- Borra et al. also summarize [Pedersen 1979](https://articles.adsabs.harvard.edu/pdf/1979A%26AS...35..313P) as finding no significant helium-line strength variability in ten observations over 60 days. [Manfroid & Renson 1983, p. 2](https://articles.adsabs.harvard.edu/pdf/1983IBVS.2311....1M#page=2) group HD 224926 with stars appearing constant in September 1981 within their sensitivity. [Adelman 1998](catalogs/Adelman.tsv) lists HR 9087 in the HgMn photometry table with 0.02 mag amplitude and no proposed period in that row. The [STEREO study](https://arxiv.org/pdf/1110.6283#page=6) flags blending for the 3.1604-day lead.
- If the Wang period is rotational, 2πR/P with R = 3.4 solar radii gives 157.7 km/s. Projected speeds of 55–68 km/s give inclinations of 20.4°–25.5°. This geometry is feasible. The period's proximity to C and the chemical peculiarities justify keeping rotation open. The radio upper limit contributes no positive evidence for rotation or a magnetosphere.

## Scope of the reference screen

The [234 bibliographic records](catalogs/refs.csv) and [row-by-row coverage](catalogs/screen.csv) join on bibcode. The screen checks object aliases, magnetic fields, oscillations, time variability, radio terms and chemical peculiarities. The categories are leads. In this literature 29 Psc is often a calibration star. Mentions of candidate pulsators elsewhere in the same paper are insufficient.

| Best available text in the automated screen | Records |
|---|---:|
| OpenAlex abstracts matched by DOI | 86 |
| Crossref abstracts matched by DOI | 11 |
| Semantic Scholar abstracts matched by DOI | 35 |
| Springer article metadata | 1 |
| Additional digitized first pages | 36 |
| Additional first pages with optical character recognition | 37 |
| Title only | 28 |
| **Total** | **234** |

Of 75 archived first pages, two also had indexed abstracts. We count them once. The opening-page scan used up to 4,200 characters, which may include unrelated text or omit the abstract. The 28 title-only entries include several old catalog papers. We checked some such catalog rows separately, including the 2019 magnetic catalog. The commercial index and public archive queries had access and rate limits. No personal API key was used. Neither this screen nor the earlier targeted queries amount to full-text coverage. No checked source explicitly identified the paired fast signals as pulsations of this star. This does not establish priority.

Optional refresh after installing the extra requirements runs with `python screen.py` then `python supplement.py`. The first script respects service limits and caches public responses. For OCR put the [English Tesseract model](https://github.com/tesseract-ocr/tessdata_fast/blob/main/eng.traineddata) under the ignored refresh directory (Git blob bbef4675053b5b468cdb477053e28b1c698ba08e). The supplement checks matching DOIs, then available article openings and records coverage in refresh/screen/combined.csv. Full abstracts and paper scans are excluded from the repository. The stored 2026 screen is a snapshot and subsequent service responses may differ.
