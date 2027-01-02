# Disk Detective × Eclipsing-Binary Cross-Match

Date: 2026-10-02
Scripts: `src/crossmatch/` (catalogue build, cross-match, sanity checks, tables) and `src/pipeline/` (TESS light curves, PHOEBE)

## Goal

Find the next DD objects to model after J0719 and J1122: Disk Detective targets that are also catalogued eclipsing binaries, that hold up under SED, photometry and confusion checks, and that have usable TESS data for the PHOEBE pipeline.

## Inputs

| List | Source | Rows |
|---|---|---:|
| DD1.0 | `WZ_subjects_*.txt` (35 IPAC tables, AllWISE + 2MASS; from `~/Downloads/WZSubs.zip`, duplicate `-5to-4 copy` file skipped) | 412,729 unique |
| DD2.x | `data/catalogs/DDv2.1_Wise_Ids.txt` (AllWISE designations; positions parsed from the name) | 1,419 unique |
| Previous EB list | `data/catalogs/EB_WiseID_previous.txt` (`EB_WiseID.txt.lf`) | 7,827, of which only 6 are DD1 objects (J0719, J1122, J0136+62, J2039+46, J2052+44, J2219+61) |

The WZSubs folder is not committed (86 MB). Unzip `WZSubs.zip` into `data/catalogs/` to rebuild it.

## EB surveys cross-matched (3″ radius)

Fourteen VizieR EB/variable catalogues went through the CDS XMatch service. ASAS-SN is not served by XMatch, so its EA/EB/EW classes (154,530 stars) were downloaded and matched locally.

| Survey | VizieR | Eclipsing selection | DD1 matches | DD2 matches |
|---|---|---|---:|---:|
| Gaia DR3 variability classifier † | I/358/vclassre | Class = ECL | 407 | 0 |
| VSX | B/vsx/vsx | type token E/EA/EB/EW/ED/EC/ESD/E-DO (EP planets excluded) | 566 | 2 |
| ZTF periodic variables (Chen+2020) | J/ApJS/249/18 | EA, EW | 108 | 0 |
| ATLAS variables (Heinze+2018) | J/AJ/156/241 | CBF, CBH, DBF, DBH | 76 | 1 |
| ASAS-SN variables | II/366 | EA, EB, EW | 58 | 1 |
| ASAS-3 | II/264/asas3 | EC, ED, ESD | 33 | 0 |
| OGLE LMC EBs | J/AcA/66/421 | C, NC | 31 | 0 |
| TESS OBA-type EBs (IJspeert+2021) | J/A+A/652/A120 | all | 26 | 0 |
| TESS EB catalogue (Prša+2022) | J/ApJS/258/16 | all | 24 | 5 |
| WISE variables (Chen+2018) | J/ApJS/237/28 | EA, EW | 22 | 0 |
| CRTS North / South | J/ApJS/213/9, J/MNRAS/469/3688 | Cl 1–3 | 7 / 4 | 1 / 0 |
| NSVS (Hoffman+2009) | J/AJ/138/466 | Vcl A/W/B | 3 | 0 |
| OGLE-IV EB parameters (Wang+2024) | J/ApJS/275/12 | all | 3 | 0 |
| Kepler EBs | J/AJ/151/68 | all | 2 | 0 |
| DEBCat | V/152 | all | 1 (CW Cep) | 0 |
| **Unique DD objects** | | | **800** | **9** |

† The Gaia entry is the general machine-learning variability classifier (`vari_classifier_result`), not the dedicated EB pipeline (`vari_eclipsing_binary`, I/358/veb), because `veb` has no coordinates for XMatch. **Follow-up check** (`src/crossmatch/gaia_veb_join.py`, Gaia archive TAP join → `outputs/crossmatch/dd1_gaia_veb.csv`):
- all 408 Gaia `ECL` matches have a `vari_eclipsing_binary` solution;
- 358 of them also have a period from another survey, and for **342 of those (96%) the Gaia period agrees** within 1%, allowing ×2 and ×½ aliases.
- **Correction (2026-10-06):** that 96% is partly circular, because 274 VSX entries are Gaia DR3 re-ingests and carry the Gaia period. Against periods from surveys that are not Gaia-derived (102 objects), the Gaia period agrees for **90 (88%)**. See "Reliability of the Gaia and VSX EB labels" below.

The 16 disagreements are mostly Gaia period aliases. Tier-A examples:

| Object | Gaia period | Other surveys and TESS |
|---|---:|---:|
| J173224.94−364153.9 | 2.722 d | 2.959 d |
| J024542.12+480837.8 | 12.66 d | 6.864 d |

The Gaia `ECL` class is a reliable EB indicator for this sample. Its periods should be checked against TESS rather than adopted directly.

None of the 800 DD1 matches were in the old `EB_WiseID` list apart from J0719 (VSX type `ED`). That list came from a different source, so this search is almost entirely new ground.

VSX re-ingests Gaia, ASAS-SN, ZTF, ATLAS and TESS classifications. Independent confirmation is therefore counted after mapping each VSX entry back to its parent survey (`n_independent`).

## Sanity checks

`src/crossmatch/sanity_checks.py` queries AllWISE (qph/ccf/ex flags), Gaia DR3 (12″ cone), TIC v8.2 and SIMBAD for every match, then applies:

| Check | Rule | DD1 pass rate |
|---|---|---:|
| match | nearest separation ≤ 1.5″ or ≥ 2 independent surveys | 82% |
| multi_survey | ≥ 2 independent EB surveys | 18% |
| period | survey periods agree within 1% (allowing ×2 / ×½ aliases) | 99% |
| period_plausible | 0.15–30 d; contact classes (EW/EC/CBF/CBH) < 1.5 d | 78% |
| wise_quality | W3 and W4 `qph` A/B, `ccf` 0 or d, `ex` = 0 | 74% |
| **ir_excess (blackbody check)** | W3 or W4 ≥ 5σ above **both** a free blackbody fitted to J,H,Ks,W1 **and** a blackbody fixed at the TIC Teff; the excess band must have qph A/B (not an upper limit) | 83% |
| **photosphere (photometry check)** | catalogue-Teff blackbody fits J,H,Ks,W1 with χ² < 60 (no strong near-IR/hot-dust excess) | 27% |
| dust_over_ff | single-temperature dust blackbody fits W2–W4 excess better than free-free (α = −0.1…0.6) | 79% |
| unconfused | no Gaia source within 6″ brighter than G+2.5; neighbours within 12″ < 25% of target G flux | 67% |
| tess_usable | TIC contamination ratio < 0.3 and Tmag < 14.5 | 67% |
| not_evolved_or_wind | SIMBAD type not LPV/Mira/AGB/RSG/WR/Be/emission-line/PN/symbiotic/supergiant | 67% |
| nearby | Gaia distance < 3 kpc (GSP-Phot, else 1/parallax if S/N > 5) | — |

Tiers:
- **A**: every critical check passes, plus photosphere, dust_over_ff, ≥ 2 independent surveys, nearby, and not a SIMBAD YSO.
- **B**: every critical check passes, but the object is single-survey, a YSO, fails the photosphere check, or is distant.
- **C**: fails a critical check (match, period plausibility, WISE quality, IR excess, confusion, TESS usability, evolved/wind type).

Result: **DD1 12 A / 119 B / 669 C; DD2 0 / 0 / 9.**

### Disk Detective 1.0 excess methodology vs ours (added 2026-10-06)

Sources: Kuchner et al. 2016 (ApJ 830, 84; arXiv:1607.05713) and Silverberg et al. 2018 (ApJ 868, 43; arXiv:1809.09663), read through ar5iv. Thresholds are quoted from the text. Table-level details were not checked.

**DD1.0 selection (a W1−W4 colour cut, not an SED fit):**
- [W1]−[W4] > 0.25 mag, a ≥26% excess over a Rayleigh–Jeans slope from W1 to W4 (`w4mpro < w1mpro − 0.25`);
- [W1]−[W4] > 5σ of the colour error;
- W4 S/N ≥ 10 (`w4snr`), and W4 profile-fit `w4rchi2 < 1.3`;
- no AllWISE contamination flags (`cc_flags`, `ext_flg`, `xscprox`, `na`/`nb`, `n_2mass` cuts);
- for M stars, [W1]−[W4] > 0.9;
- W4 is the primary band. W3 plays no role in selection, and the papers do not fit SEDs, dust temperatures or L_IR/L★ for the candidate lists.

**DD1.0 vetting (the "quality labels"):**
- Volunteers classify image flipbooks (DSS, 2MASS, WISE; 10.5″ circle) into six labels: *Multiple objects in the red circle*, *Object moves off the crosshairs*, *Extended beyond circle in WISE images*, *Empty circle in WISE images*, *Not round in DSS2 or 2MASS*, and *None of the above / good candidate*.
- A subject is "good" when the majority choose *good candidate*. About 90% of subjects are rejected at this stage.
- Advanced users then check the literature (SIMBAD/VizieR) to remove M giants, classical Be stars and AGN (14% of good subjects), needing at least two opinions per object.
- High-resolution imaging (Robo-AO, RetroCam) finds background contaminants in 7% ± 1% of followed-up targets. For each contaminant, the W4 contribution (M-dwarf or flat-spectrum SED) is subtracted and [W1]−[W4] recomputed to see whether the excess survives.

**How ours differs:**
- **Excess significance.** We fit SEDs (blackbody photospheres, then the PHOEBE two-star photosphere) and require ≥5σ in W3 or W4. DD1.0 uses a model-free W1−W4 colour cut, so a W4-only DD object can pass theirs and still fail ours if the photosphere explains it.
- **W3.** We accept W3-only excess. DD1.0 does not select on W3 at all.
- **Contamination.** Our WISE image check plus Gaia crowding stands in for their volunteer labels and high-resolution imaging. Their labels are independent visual vetting we do not yet use.

**To do** (in "Daily next steps"): add `dd_w1w4`, `dd_w1w4_sigma`, `dd_w4snr`, `dd_w4rchi2` and `dd_flags_ok` columns to the scored tables, plus the DD1.0 volunteer quality labels, and report where our tiers disagree with DD1.0's selection. This needs AllWISE `w1mpro`, `w4mpro`, their errors, `w4snr`, `w4rchi2`, `cc_flags` and `ext_flg`, which are in the WZ_subjects tables or the AllWISE cache. Neither is in the repo yet.

### WISE image check

Catalogue W3/W4 photometry can have clean flags (qph A, ccf 0) and still be dominated by extended nebulosity. `src/crossmatch/wise_cutouts.py` pulls 2′×2′ AllWISE W1–W4 cutouts from SkyView for every tier-A/B object (images in `outputs/crossmatch/wise_cutouts/`). It then measures whether a compact W3 or W4 source (S/N ≥ 5) sits within 4″ of the star. A failure blocks tier A but only demotes the object to B for visual review, because the S/N estimate can be fooled by bright nebular gradients. J0719 itself fails the automated check, yet its images show a compact, centred W3/W4 source.

Confirmed by eye as nebular contamination (no compact W3/W4 source at the star): **J102247.90−620315.5, J204142.75+463029.3, J124645.61−653628.5**. All three were tier A before the image check.

**Contact sheets (11-09, Kyle's PC; preliminary verdicts 11-10, cloud).** `outputs/crossmatch/wise_cutouts/contact_sheets/` holds W1–W4 contact sheets for all 131 tier A/B objects and `review_sheet.csv`. The 11-10 cloud run added a preliminary look (`claude_prelim`, `claude_note`) for the 26 tier-B objects that fail the automated image check; Kyle's `by_eye_verdict` column is still blank and is the one that counts.

| Preliminary verdict | n | Objects |
|---|---:|---|
| compact source at the star (automated check likely wrong) | 4 | J071951.40−240400.6, J231908.57+582521.6, J180552.58−132731.7, J195218.88+252404.4 |
| weak / marginal | 3 | J210640.25+464831.9, J195533.41+250034.1, J125119.04−571955.7 |
| neighbour inside the beam | 3 | J085722.48−481433.3, J053749.52−664011.4 (LMC), J112754.19−615955.3 |
| nebular | 16 | the rest, incl. the three confirmed above |

Assumed, not verified: these are judged from PNG contact sheets only, with no photometry. If Kyle confirms the four "compact" objects, they would pass `c_wise_image`; whether that moves any to tier A also depends on their other step-2 checks (J0719 still fails `c_multi_survey`).

### DD2 result

All nine DD2 matches are nearby M dwarfs (high proper motion). Their W4 "excess" comes from W4 upper limits (`qph` = `AAAU`), so none survive the quality check. DD2 yields no usable EB candidate from these surveys. J0136, J0333, J2039, J2052 and J2219, the earlier DD2-named targets, are not catalogued EBs in any of these surveys.

### Example of the checks working

- **CW Cep** (DEBCat, B0.5V+B0.5V, P = 2.73 d) has strong W3/W4 excess, but free-free fits it better than dust (χ² 0.8 vs 16.8) and SIMBAD lists it as Be*. It is correctly sent to tier C as a wind/free-free source, not a debris disk.
- Tier A initially included two LMC systems (J0454−67 and J0537−66, ~14 kpc, W4 300–700× photosphere). At that distance the 12″ W4 beam covers almost a parsec, so the `nearby` check now removes them.

## Tier-A candidates

`*` marks objects with no TIC Teff, where the excess is measured against the free-temperature blackbody only.

| DD1 designation     | EB surveys (indep.)                                    |   P (d) | TIC Teff   | W3σ / W4σ    | W4 obs/phot   | T_dust (K)   |   Tmag | d (pc)   |   RUWE |   TESS sect. | SIMBAD   | failed checks   |
|:--------------------|:-------------------------------------------------------|--------:|:-----------|:-------------|:--------------|:-------------|-------:|:---------|-------:|-------------:|:---------|:----------------|
| J073937.23-363011.8 | gaia_dr3;tess_oba_ebs;vsx;wise_chen2018 (4)            |  0.9551 | –          | 2.6* / 17.5* | 5.6*          | 125*         |    8.2 | 396      |   1.07 |            5 | EclBin   |                 |
| J221843.61+544715.0 | asassn;atlas_heinze2018;gaia_dr3;vsx;wise_chen2018 (4) |  1.6692 | 6911       | 18.4 / 13.7  | 26.2          | 162          |   11.5 | 1268     |   0.96 |            8 | SB*      |                 |
| J024542.12+480837.8 | gaia_dr3;vsx;wise_chen2018 (3)                         |  6.8639 | 8664       | 0.5 / 10.7   | 2.8           | 109          |    8.3 | 907      |   0.89 |            3 | SB*      |                 |
| J173224.94-364153.9 | gaia_dr3;tess_oba_ebs;vsx (3)                          |  2.959  | –          | -0.4* / 6.6* | 2.6*          | 40*          |    8.4 | 804      |   1.01 |            4 | EclBin   |                 |
| J223949.47+583254.4 | gaia_dr3;vsx;wise_chen2018 (3)                         |  3.0922 | 8188       | 0.1 / 5.8    | 2.1           | 84           |    8.9 | 989      |   1.17 |            4 | EclBin   |                 |
| J231201.40+532028.6 | gaia_dr3;vsx (2)                                       |  6.8495 | 8547       | 5.1 / 12.3   | 3.3           | 179          |    8.6 | 742      |   0.89 |            5 | EclBin   |                 |
| J223553.38+500414.8 | tess_ebs;tess_oba_ebs (2)                              | 10.9206 | 12746      | -0.5 / 8.4   | 1.6           | 40           |    6.3 | 566      |   1.05 |            7 | SB*      |                 |
| J160415.99-562627.3 | gaia_dr3;vsx (2)                                       |  2.2078 | 10970      | 1.1 / 8.7    | 3.7           | 117          |    8.9 | 950      |   0.73 |            6 | EclBin   |                 |
| J141909.42-565518.1 | tess_oba_ebs;vsx (2)                                   | 16.6336 | –          | -0.0* / 8.5* | 2.9*          | 40*          |    8.4 | 788      |   0.86 |            7 | EclBin   |                 |
| J045912.77+165543.8 | gaia_dr3;vsx (2)                                       |  1.0227 | 8714       | 2.1 / 8.4    | 2.9           | 144          |    8.7 | 458      |   1.31 |            4 | EclBin   |                 |
| J220912.52+582025.0 | atlas_heinze2018;vsx;ztf_chen2020 (2)                  |  1.4813 | –          | 8.0* / 7.5*  | 2.8*          | 234*         |   12.1 | –        |  42.76 |            9 | EclBin   |                 |
| J033226.58+520357.1 | gaia_dr3;vsx (2)                                       |  1.4471 | 10465      | 1.9 / 7.3    | 2.5           | 150          |    8.3 | 683      |   2.08 |            4 | EclBin   |                 |

Notes:
- **J221843.61+544715.0** is the cleanest debris-like SED. It is photospheric through W2, then has a 162 K excess at 18σ (W3) and 14σ (W4), with f_IR ≈ 4×10⁻³. It has 4 independent EB detections and 8 TESS sectors.
- J220912.52+582025.0 has Gaia RUWE = 42.8, which suggests an unresolved visual companion. Treat its W3/W4 excess with caution.
- J073937, J173224 and J141909 have no TIC Teff (hot OB stars). Their excess relies on the free blackbody, and dust vs free-free should be re-checked with a hot-star atmosphere.
- W4-only excesses of 2–3× (J0245, J2239, J0459, J0332, J1604, J1419, J2235) are statistically significant but weaker. Inspect the unWISE W4 images before claiming dust.

## Tier-B (top 40 by score)

| DD1 designation     | EB surveys (indep.)                                |    P (d) | TIC Teff   | W3σ / W4σ     | W4 obs/phot   | T_dust (K)   |   Tmag | d (pc)   |   RUWE |   TESS sect. | SIMBAD    | failed checks           |
|:--------------------|:---------------------------------------------------|---------:|:-----------|:--------------|:--------------|:-------------|-------:|:---------|-------:|-------------:|:----------|:------------------------|
| J102247.90-620315.5 | asassn;gaia_dr3;tess_oba_ebs;vsx;wise_chen2018 (4) |   2.2136 | –          | 16.2* / 9.9*  | 30.5*         | 183*         |   11.5 | 2263     |   0.92 |            7 | EclBin    | wise_image              |
| J204142.75+463029.3 | asassn;gaia_dr3;vsx;ztf_chen2020 (3)               |   2.3934 | 7463       | 3.7 / 10.3    | 63.2          | 182          |   13.5 | 2331     |   1.08 |            9 | EclBin    | wise_image              |
| J124645.61-653628.5 | asassn;gaia_dr3 (2)                                |   3.7479 | 12362      | 14.2 / 10.8   | 39.6          | 236          |   12.7 | 1924     |   0.94 |            7 | EclBin    | wise_image              |
| J235953.92+660910.2 | asassn;gaia_dr3;vsx;wise_chen2018;ztf_chen2020 (4) |   0.3275 | 6123       | 5.2 / 12.2    | 75.5          | 136          |   14.4 | 753      |   0.99 |            8 | EclBin    | photosphere;wise_image  |
| J045439.87-671306.0 | gaia_dr3;ogle_lmc_ecl;tess_oba_ebs;vsx (3)         |   1.7889 | –          | 5.2* / 13.7*  | 305.8*        | 117*         |   13.5 | 14780    |   1.29 |           44 | EclBin    | nearby;wise_image       |
| J053749.52-664011.4 | gaia_dr3;ogle_lmc_ecl;tess_oba_ebs;vsx (3)         |   1.9325 | –          | 4.0* / 11.1*  | 690.9*        | 115*         |   14.5 | 14224    |   2.44 |           43 | EclBin    | nearby;wise_image       |
| J225051.52+604854.8 | asassn;gaia_dr3;vsx (3)                            |  28.8265 | 6593       | 23.9 / 18.0   | 5.3           | 1339         |   11.1 | 1502     |   1.34 |            8 | EclBin    | photosphere             |
| J233034.93+663345.5 | gaia_dr3;tess_ebs;vsx (3)                          |   6.56   | 8736       | 6.8 / 6.7     | 2.3           | 252          |    9.9 | 900      |   0.92 |            9 | EclBin    | photosphere             |
| J043930.11-323306.5 | asas3;vsx (2)                                      |   0.358  | 5097       | 32.6 / 35.4   | 45.7          | 280          |    9.5 | 373      |   1.14 |            6 | Star      | photosphere             |
| J032549.83+311023.7 | asassn;ztf_chen2020 (2)                            |   1.1454 | 4636       | 28.0 / 35.3   | 38.9          | 193          |   10.8 | 287      |   1.07 |            6 | TTauri*   | photosphere             |
| J230357.58+541153.7 | gaia_dr3;vsx (2)                                   | nan      | 7993       | 21.8 / 19.8   | 5.1           | 689          |    8.8 | 1525     |   0.98 |            5 | EclBin    | dust_over_ff            |
| J112938.82-595344.5 | asassn;wise_chen2018 (2)                           |   1.9167 | –          | 1.8* / 14.6*  | 47.9*         | 106*         |   11.7 | 5714     |   0.83 |            6 | EclBin    | nearby;wise_image       |
| J232537.66+613847.9 | asassn;gaia_dr3;vsx (2)                            |   1.9221 | 8862       | 4.0 / 13.3    | 18.6          | 128          |   11.6 | 3556     |   2.95 |            9 | EclBin    | nearby                  |
| J222457.26+513651.5 | vsx (1)                                            | nan      | –          | 30.8* / 35.4* | 46.3*         | 215*         |   12   | 275      |  13.74 |            7 | EclBin    | multi_survey            |
| J075739.78+773434.9 | gaia_dr3 (1)                                       | nan      | 7042       | -2.7 / 16.3   | 1.8           | 40           |    6.6 | 250      |   0.96 |            8 | EclBin    | multi_survey            |
| J060413.65-071148.3 | asassn;vsx (1)                                     |   0.6657 | 7874       | 28.0 / 17.6   | 23.9          | 234          |   10.5 | 402      |   1.22 |            3 | EclBin    | multi_survey            |
| J042859.11+362311.0 | crts_drake2014;vsx (1)                             |   0.9375 | –          | 28.2* / 17.6* | 16.9*         | 276*         |   14.4 | –        | nan    |            3 | EclBin    | multi_survey            |
| J080957.52-490820.1 | tess_oba_ebs (1)                                   | nan      | 13589      | 12.6 / 17.2   | 9.0           | 176          |    9   | 383      |   0.94 |            7 | Star      | multi_survey            |
| J214345.90+510535.5 | asassn (1)                                         |   4.2485 | 10277      | 11.4 / 16.8   | 44.7          | 141          |   11.5 | 2149     |   0.84 |            6 | Star      | multi_survey            |
| J161205.04-204340.7 | vsx (1)                                            |  18.5819 | –          | 21.4* / 16.7* | 9.1*          | 247*         |   11.9 | 123      |   4.25 |            1 | OrionV*   | multi_survey            |
| J003939.39+614202.9 | vsx (1)                                            |  19.0586 | 10642      | 19.3 / 17.3   | 4.3           | 421          |    8.4 | 569      |   1.05 |            6 | Star      | multi_survey            |
| J110859.18-564050.5 | tess_oba_ebs (1)                                   | nan      | –          | 10.9* / 15.4* | 15.5*         | 159*         |   10.1 | 2522     |   0.9  |            7 | Star      | multi_survey            |
| J171047.03-442701.4 | gaia_dr3 (1)                                       | nan      | 9510       | 4.0 / 15.4    | 19.6          | 143          |   11.6 | 2086     |   1.52 |            6 | SB*       | multi_survey            |
| J200336.35+310625.0 | gaia_dr3;vsx (1)                                   |   1.1675 | 10597      | -2.7 / 14.7   | 14.8          | 40           |   10.4 | 2458     |   0.97 |            8 | EclBin    | multi_survey;wise_image |
| J210423.04+503307.0 | gaia_dr3;vsx (1)                                   |   3.4195 | –          | -1.6* / 13.8* | 16.0*         | 40*          |   13.2 | 1333     |   5.53 |            8 | EclBin    | multi_survey            |
| J085722.48-481433.3 | gaia_dr3;vsx (1)                                   |   3.5092 | 3994       | 3.0 / 13.7    | 36.3          | 118          |   13.3 | 1895     |   1.03 |            8 | EclBin    | multi_survey;wise_image |
| J071951.40-240400.6 | vsx (1)                                            |   1.0118 | –          | 7.0* / 12.8*  | 9.8*          | 151*         |    9   | 1464     |   1.35 |            7 | PulsV*    | multi_survey;wise_image |
| J040818.25+322736.0 | vsx (1)                                            |   2.334  | 8248       | 2.2 / 11.7    | 2.5           | 155          |    7.4 | 159      |   1.01 |            6 | Star      | multi_survey            |
| J070132.37-132625.3 | gaia_dr3 (1)                                       | nan      | 10866      | 8.7 / 12.5    | 5.7           | 177          |    9.1 | 1102     |   0.86 |            4 | EclBin    | multi_survey            |
| J082053.67-622336.3 | tess_oba_ebs (1)                                   | nan      | 13062      | 11.2 / 11.8   | 2.6           | 328          |    7.9 | 424      |   0.87 |           20 | Variable* | multi_survey            |
| J120726.23-604131.7 | gaia_dr3;vsx (1)                                   |   4.7616 | –          | 15.5* / 11.1* | 25.9*         | 197*         |   11.6 | 1433     |   0.85 |            8 | EclBin    | multi_survey;wise_image |
| J160558.63-194903.1 | atlas_heinze2018 (1)                               |   3.7532 | 3224       | 26.6 / 10.7   | 14.7          | 262          |   13.6 | 159      |   1.09 |            1 | OrionV*   | multi_survey            |
| J085125.73-415632.3 | gaia_dr3;vsx (1)                                   |  10.1516 | 10496      | 17.9 / 10.4   | 15.6          | 207          |   11.5 | 2032     |   0.89 |            5 | EclBin    | multi_survey            |
| J125119.04-571955.7 | asassn;vsx (1)                                     |   1.3947 | 6394       | 18.5 / 10.2   | 15.9          | 195          |   12   | –        | nan    |            7 |           | multi_survey;wise_image |
| J092427.58-461754.5 | gaia_dr3;vsx (1)                                   |   2.2679 | 5079       | 8.8 / 9.9     | 5.3           | 181          |   10.9 | 758      |   1.51 |            8 | EclBin    | multi_survey            |
| J094742.50-562630.0 | tess_oba_ebs (1)                                   | nan      | –          | 0.6* / 9.4*   | 4.7*          | 99*          |    9.1 | 697      |   0.94 |            8 | Star      | multi_survey            |
| J032319.22+512329.3 | vsx (1)                                            |   4.5065 | 9154       | 14.1 / 9.3    | 12.7          | 180          |   10.7 | 758      |   0.92 |            3 | EclBin    | multi_survey            |
| J203732.75+461923.2 | vsx (1)                                            |   0.1776 | 6057       | 8.1 / 9.1     | 11.5          | 184          |   11.9 | 1279     |   2.05 |            9 | delSctV*  | multi_survey;wise_image |
| J060533.48+221628.8 | vsx (1)                                            | nan      | 12695      | 13.3 / 9.0    | 10.2          | 183          |    9.6 | 920      |   1.11 |            6 | Star      | multi_survey            |
| J200145.46+384406.9 | tess_ebs (1)                                       |   0.3817 | 10857      | 4.9 / 8.3     | 2.2           | 223          |    7.9 | 335      |   0.84 |            9 |           | multi_survey            |

## Light curves

`src/pipeline/fetch_tess_lc.py` downloads SPOC / TESS-SPOC / QLP light curves, median-normalises each orbit, clips only upward outliers, refines the period, and builds an eclipse-adaptive, sector-consensus phase-binned PHOEBE input. It also:
- tests odd/even primary depths cycle by cycle, with errors from eclipse-to-eclipse scatter, and doubles the period only if they differ by > 4σ **and** there is no secondary at phase 0.5;
- locates the secondary eclipse phase and widths, so eccentric systems are detected automatically (J1604: φ₂ = 0.541; J1419: 0.578; J2325: 0.452).

![tier-A light curves](../outputs/crossmatch/tierA_lightcurve_montage.png)

Light-curve notes: J0454−67 and J0537−66 (LMC) are dominated by pulsation-like variability, and J2319+58 (P = 20.4 d) is too sparsely sampled. All three are poor PHOEBE targets.

## PHOEBE modelling status (2026-10-02)

### Finished fits (7)

`src/pipeline/run_phoebe_candidate.py`: grid → Nelder–Mead → emcee (12×30) → high-resolution recompute. q is fixed at 0.8 and there is one optimiser start. Full results are in `outputs/candidates/<name>/<name>_phoebe_result.json`, with fit plots alongside.

| target | P (d) | i (°) | r1/r2 (R/a) | T1/T2 (K) | e | l3 | R1/R2 (R☉, assumed M) | χ²_red | rms (ppt) | eclipse bias σ (pri/sec) | d_phot/d_Gaia | W3σ/W4σ vs binary | fit | no bias | phot. | dist. | excess | all |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| J033226.58+520357.1 | 1.44710 | 64.51 | 0.274 / 0.252 | 10465 / 7240 | 0 (fixed) | 0.00 | 2.52 / 2.32 | 135.2 | 8.12 | 23.2 / 16.0 | 0.57 | -0.1 / 7.0 | ✗ | ✗ | ✓ | ✗ | ✓ | **✗** |
| J045912.77+165543.8 | 1.02269 | 69.35 | 0.232 / 0.185 | 8714 / 5357 | 0 (fixed) | 0.00 | 1.52 / 1.21 | 40.4 | 2.92 | 12.9 / -19.6 | 0.44 | -0.4 / 8.0 | ✗ | ✗ | ✓ | ✗ | ✓ | **✗** |
| J112238.89-592027.5 (7sector) | 4.79170 | 89.80 | 0.099 / 0.033 | 7705 / 4410 | 0 (fixed) | 0.16 fit | 1.68 / 0.57 | 1.8 | 1.86 | -3.2 / -0.8 | 0.51 | 32.0 / 12.6 | ✓ | ✗ | ✗ | ✗ | ✓ | **✗** |
| J141909.42-565518.1 | 16.63373 | 89.24 | 0.094 / 0.047 | 10875 / 10545 | 0.145 | 0.00 | 4.56 / 2.27 | 0.9 | 3.18 | -2.5 / 1.1 | 0.91 | -0.1 / 8.5 | ✓ | ✓ | ✓ | ✓ | ✓ | **✓** |
| J221843.61+544715.0 | 1.66926 | 74.06 | 0.289 / 0.151 | 6911 / 5254 | 0 (fixed) | 0.00 | 2.30 / 1.20 | 47.0 | 3.65 | 13.6 / 20.6 | 0.65 | 18.0 / 13.7 | ✗ | ✗ | ✓ | ✓ | ✓ | **✗** |
| J223949.47+583254.4 | 3.09244 | 89.75 | 0.327 / 0.185 | 8188 / 5989 | 0 (fixed) | 0.00 | 4.31 / 2.44 | 249.5 | 10.51 | -55.6 / 14.9 | 0.53 | -1.1 / 5.6 | ✗ | ✗ | ✓ | ✗ | ✓ | **✗** |
| J223949.47+583254.4 | 3.09244 | 88.69 | 0.322 / 0.182 | 8188 / 6016 | 0 (fixed) | 0.00 | 4.25 / 2.41 | 242.7 | 10.31 | -55.0 / 18.7 | 0.52 | -1.1 / 5.6 | ✗ | ✗ | ✓ | ✗ | ✓ | **✗** |
| J231201.40+532028.6 | 6.84953 | 84.26 | 0.192 / 0.094 | 8547 / 8355 | 0 (fixed) | 0.00 | 4.41 / 2.15 | 4.4 | 5.38 | -3.1 / -4.8 | 0.84 | 5.1 / 12.3 | ✓ | ✗ | ✓ | ✓ | ✓ | **✗** |

![round-1 fits](../outputs/candidates/phoebe_fits_montage.png)

**First candidate to pass every check: J141909.42−565518.1** (`outputs/candidates/J141909.42-565518.1/`)

| Property | Value |
|---|---|
| Orbit | P = 16.634 d, eccentric: e = 0.145, ω = 22°; secondary eclipse at φ = 0.585 |
| Geometry | i = 89.2°; r₁/r₂ = 0.094/0.047; T2/T1 = 0.97 (T1 = 10,875 K from Gaia GSP-Phot, no TIC Teff); total (flat-bottomed) secondary eclipse |
| Light-curve fit | χ²_red = 0.92, rms 3.2 ppt; eclipse bias −2.5σ / +1.1σ (passes, but the primary is close to the 3σ limit) |
| Blackbody/photometry | binary photosphere fits J, H, Ks, W1 with χ² = 0.1; d_phot/d_Gaia = 0.91 (Gaia 788 pc) |
| IR excess | W4 survives against the binary photosphere at 8.5σ (W4 ≈ 2.9× photosphere); W3 shows no excess |
| WISE image | compact, centred W4 source (S/N 6) with some diffuse surroundings |

Caveats:
- The excess is W4-only, so the dust temperature is unconstrained (the fit sits at the 40 K grid edge). This is cold dust or an unresolved W4 contaminant.
- Masses are assumed, so the absolute radii (4.6 / 2.3 R☉) are only indicative.

Next steps for J1419:
- check W4 at higher resolution (Spitzer MIPS 24 µm or AKARI, if available);
- check whether its eclipse times drift (apsidal motion), using `eclipse_timing.py`.

![J1419 fit](../outputs/candidates/J141909.42-565518.1/J141909.42-565518.1_phoebe_fit.png)

The other six fits do not pass yet. Per target:

| Target | Outcome | Next step |
|---|---|---|
| J1122 (7 sectors) | Good light-curve fit: χ²_red 1.8, rms 1.9 ppt, i = 89.8°, l3 = 0.16 (fitted), T2/T1 = 0.57. Fails the binary-photosphere JHKW1 check (χ² 116) and the distance check, and the primary bias is borderline (−3.2σ). | — |
| J2312+53 | Closest candidate: χ²_red 4.4, distance ratio 0.84, W3/W4 excess survives the binary photosphere (5.1σ / 12.3σ). Small S-shaped eclipse residuals remain. | Round 2 starts dt0 from the measured eclipse phase. |
| J2218+54 | Good overall shape (rms 3.7 ppt), excess survives (18σ / 14σ), distance ratio 0.65. Eclipse residuals carry structure; the light curve has an O'Connell asymmetry, so a spot is likely needed. | Round 2 fits q. |
| J0332+52, J2239+58 | Wrong local minimum: the model gives a V-shaped eclipse where the data are flat-bottomed (total eclipse). | Round 2 uses multi-start and k = 1.3. |
| J0459+16 | Strong ellipsoidal variation; q fixed at 0.8 cannot match it. | Round 2 fits q. |

### Blackbody/distance check: systematic result

At the Gaia distance (parallax S/N 34–89, with GSP-Phot and 1/parallax agreeing within 5%), every system is **1.4–5× more luminous** than a main-sequence binary with the TIC Teff and the fitted geometry:

| Target | d_phot / d_Gaia | Luminosity factor |
|---|---:|---:|
| J2312 | 0.84 | 1.4 |
| J2218 | 0.65 | 2.4 |
| J0332 | 0.57 | 3.0 |
| J2239 | 0.53 | 3.5 |
| J1122 | 0.51 | 3.8 |
| J0459 | 0.44 | 5.1 |

The TIC single-star radii (3.7–10.6 R☉) say the same thing. Possible explanations:
1. TIC Teffs underestimated because of reddening (these are low-latitude stars), so the stars are really hotter and more massive;
2. evolved components;
3. a luminous third star (real l3).

For J0459 (P = 1.02 d) the implied total mass under (2) is implausible, so (1) or (3) is more likely. **This matters for the disk interpretation:** if a third star dominates the SED, the IR excess may not belong to the EB. The runner now writes `distance_scaling` (implied luminosity, sma and mass) into every result.

### Round 2: running at handoff

Code changes for round 2:
- q is fitted for Roche systems (P < 3 d);
- k = 1.3 added to the grid;
- multi-start Nelder–Mead from the top 3 distinct grid points;
- dt0 starts from the measured eclipse phase;
- at least 2 × ndim emcee walkers (the 7-parameter eccentric fits crashed before);
- a cached local-optimisation result (`_localopt*.json`) so a crash cannot lose the optimisation.

| Run | Output tag | Status at handoff |
|---|---|---|
| J0332, J2239, J0459, J2218, J2312 | `_v2` | grid stage |
| J1604−56, J2325+61 (eccentric, q fitted) | — | Nelder–Mead stage (relaunched ~21:30 UTC) |

J2041+46 and J1246−65 were stopped after the image check showed nebular contamination (best χ² 857 and 1,001).

Bugs fixed while building the pipeline:
- scipy bounded Powell returned points worse than its best evaluation, so it was replaced by Nelder–Mead in normalised coordinates;
- the eclipse-width seed was inflated by ellipsoidal variation, so out-of-eclipse variation is now removed with a Fourier fit before measuring widths;
- the 2P test was too sensitive, so it was replaced by a per-cycle odd/even depth test;
- isolated bad cadences are removed with a running-median filter;
- the eccentric fits crashed at emcee because 12 walkers is fewer than 2 × 7 parameters.

### Cloud run 2026-10-03 (daily routine)

These fits ran in the cloud container with an offline-rebuilt TESS:T passband (`src/pipeline/build_tess_passband.py`). It reproduces the J1419 best-model χ² exactly (210.41). The AllWISE cache (`outputs/crossmatch/dd1_support_cache/allwise.csv`) is not in the repo, and VizieR is blocked, so **no fit below has a binary-blackbody/distance check yet**, and `passes_all` is false by construction. Run `src/pipeline/recheck_sed.py` once the cache is committed. "est. d ratio" is the `teff_distance_scaling.py` estimate: the old fit's d_phot/d_Gaia rescaled to the new radii and temperatures.

| Target (tag) | T1 (K) | i (°) | r1/r2 | q | e | χ²_red | rms (ppt) | eclipse bias σ (pri/sec) | LC checks | est. d ratio |
|---|---:|---:|---|---:|---:|---:|---:|---|---|---:|
| J024542.12+480837.8 | 8664 | 89.9 | 0.265 / 0.223 | 0.80 | 0 | 3.84 | 26.7 | −2.0 / +3.8 | fit ✓, bias ✗ | — |
| J073937.23−363011.8 | 13856 (Gaia) | 87.2 | 0.333 / 0.155 | 0.25 | 0 | 2.90 | 4.6 | −4.5 / +4.8 | fit ✓, bias ✗ | — |
| J220912.52+582025.0 | 3350 (bb) | 65.4 | 0.295 / 0.309 | 0.95 | 0 | **1.03** | 7.8 | −0.0 / −0.9 | **fit ✓, bias ✓** | — (no parallax, RUWE 43) |
| J223553.38+500414.8 | 12746 | 74.7 | 0.181 / 0.041 | 0.80 | 0.40 | 15.2 | 2.2 | −7.6 / −7.9 | ✗ | — |
| J223949.47+583254.4 (`_v3ecc`, eccentric) | 8188 | 89.2 | 0.335 / 0.191 | 0.80 | 0.064 | 235 | 10.2 | −49 / +5.6 | ✗ | — |
| J223949.47+583254.4 (`_gteff`) | 15003 | 88.7 | 0.324 / 0.179 | 0.80 | 0 | 318 | 14.5 | −89 / +22 | ✗ | 1.23 |
| J231201.40+532028.6 (`_gteff`) | 9932 | 82.7 | 0.183 / 0.110 | 0.80 | 0 | 4.91 | 5.6 | −4.3 / +2.2 | fit ✓, bias ✗ | 1.03 |
| J045912.77+165543.8 (`_gteff`) | 13966 | 67.6 | 0.253 / 0.195 | 0.82 | 0 | 22.4 (was 40.4) | 2.0 | +12.2 / +4.1 | ✗ | 0.95 (was 0.44) |

Findings:
- **The Gaia GSP-Phot Teff largely removes the luminosity excess.** Holding the fitted geometry, the Teff that gives d_phot/d_Gaia = 1 is 9,800 K (J2312), 12,800 K (J2239), 15,300 K (J0459, J0332) and 9,500 K (J2218); the TIC Teffs are 6,900–10,500 K. The real refits at the Gaia Teff move the estimated ratio to 0.95–1.23. Every one of these stars has BP−RP = 0.26–0.78, which is too red for an A/B star without reddening. Explanation (1), reddening-biased TIC Teffs, is now the leading one, ahead of a third star. This is inferred from a scaled SED, not yet from the full AllWISE check.
- J0459 at 13,966 K: χ²_red drops from 40.4 to 22.4, but the primary-eclipse bias is still +12σ.
- J2312 at 9,932 K: χ²_red 4.91 and est. d ratio 1.03, but the primary bias is −4.3σ. It is still the closest candidate after J1419.
- J2239 is not fixed by eccentricity (χ²_red 235) or by a hotter Teff (318). The −49 to −89σ primary bias means the model eclipse is too shallow whatever is tried. Next, widen the k bound above 1.4 or check for a blended or mis-phased light curve.
- J2209+58 fits the light curve (χ²_red 1.03), but it is a 3,350 K M-dwarf pair with RUWE 43 and no usable parallax. An excess around a pair of M dwarfs is unusual, and the RUWE suggests an unresolved companion. Treat it with caution.
- J0245+48: R1 = 6.1 R☉ at 8,664 K for the assumed mass, so the primary is probably evolved. The secondary bias is +3.8σ.

### Cloud run 2026-10-04 (daily routine)

The same caveats as 2026-10-03 apply: no AllWISE cache, so there is no full SED check, and "est. d ratio" is the scaled estimate from `teff_distance_scaling.py`. New runner options: `--kmax` (upper bound on k) and `--no-irrad` (reflection off).

| Target (tag) | Change | T1 (K) | i (°) | r1/r2 | q | e / l3 | χ²_red | rms (ppt) | eclipse bias σ (pri/sec) | est. d ratio |
|---|---|---:|---:|---|---:|---|---:|---:|---|---:|
| J141909.42−565518.1 (`_teffm10`) | Teff −10% | 9790 | 89.13 | 0.0945 / 0.0472 | 0.80 | 0.140 / 0 | 0.67 | 3.5 | −1.9 / +2.8 | 0.79 |
| J141909.42−565518.1 (`_teffp10`) | Teff +10% | 11960 | 89.44 | 0.0940 / 0.0469 | 0.80 | 0.139 / 0 | 0.64 | 3.8 | −0.9 / **+3.4** | 1.04 |
| J033226.58+520357.1 (`_gteff`) | Gaia Teff | 18920 | 63.5 | 0.316 / 0.236 | 0.40 | 0 / 0 | 125 | 8.1 | +19.8 / +4.2 | 1.43 |
| J231201.40+532028.6 (`_gteffecc`) | Gaia Teff, eccentric, l3 | 9932 | 86.96 | 0.170 / 0.087 | 0.80 | 0.050 / 0.01 | **2.00** | 6.9 | −4.0 / −9.2 | 0.91 |
| J223949.47+583254.4 (`_kmax`) | k ≤ 2.5 | 8188 | 88.79 | 0.325 / 0.183 | 0.80 | 0 / 0 | 245 | 10.5 | −58 / +13 | 0.53 |
| J223949.47+583254.4 (`_noirr`) | reflection off | 8188 | 80.70 | 0.321 / 0.223 | 0.80 | 0 / 0 | **17.4** (was 243) | **3.0** | −15 / +9.4 | 0.54 |
| J221843.61+544715.0 (`_t9500`) | Teff 9,500 K, q fitted | 9500 | 76.77 | 0.338 / 0.116 | 0.32 | 0 / 0 | **11.8** (was 47) | **1.5** | −6.6 / +7.6 | 1.12 |

Findings:
- **J1419 is robust to Teff.** Over ±10% Teff the geometry barely moves: i = 89.1–89.4°, r₁ = 0.094, e = 0.14. Both refits reach a lower χ² than the nominal fit (146–153 vs 210), so the nominal minimum was not fully converged. The estimated d ratio stays inside 0.6–1.8 (0.79–1.04). At +10% the secondary bias reaches 3.4σ, just over the 3σ limit. Refit at the nominal Teff from these better starting points.
- **The reflection effect was J2239's problem.** At T1 > 7,500 K the runner uses albedo 1.0, which gives reflection humps around the secondary eclipse that the data do not show. With `--no-irrad`, χ²_red drops from 243 to 17.4 and the rms from 10.5 to 3.0 ppt. The primary is still 15σ too shallow in its core. The other hot systems (J2218 at 9,500 K, J0459, J0332, J2312) probably need the same test.
- **J2218 at 9,500 K** (the Teff the scaling says gives d ratio ≈ 1) with q fitted: χ²_red 47 → 11.8, rms 3.6 → 1.5 ppt, q = 0.32, est. d ratio 1.12. The eclipse biases (−6.6/+7.6σ) still fail.
- J2312 with eccentricity and l3 (e = 0.05, l3 = 0.01): χ²_red 2.00, but the secondary bias got worse (−9.2σ).
- **Reflection off is not a general fix.** J2218 at 9,500 K with reflection off: χ²_red 18.96 (vs 11.8 with reflection), primary bias +20σ. J0459 at Gaia Teff with reflection off: χ²_red 765 (vs 22.4). Both are short-period (1.0–1.7 d) Roche systems that need the reflection/ellipsoidal terms. Use `--no-irrad` only for detached systems whose out-of-eclipse light curve is flat (J2239).
- **J160415.99−562627.3 at Gaia Teff (14,140 K, `_gteff`) passes both light-curve checks:** χ²_red 1.66, rms 1.9 ppt, eclipse bias +1.7σ / −1.1σ. The fit has i = 85.1°, r₁/r₂ = 0.213/0.171, T2/T1 = 0.97, q = 0.76 (fitted) and e = 0.063. It is the second candidate after J1419 to pass the light-curve checks. The SED/distance check is pending: there is no earlier J1604 result to scale from, and no AllWISE cache.
- **J173224.94−364153.9** (first fit, T1 = 9,800 K from the blackbody, eccentric, Roche, q fitted): χ²_red 5.52, rms 5.4 ppt, eclipse bias +8.3σ / +3.3σ. It fails both light-curve checks. The fit has i = 74.4°, r₁/r₂ = 0.245/0.191, q = 0.54, e = 0.027. It has no TIC or Gaia Teff; it took about 7 h of CPU.

### Cloud run 2026-10-05 (daily routine)

The same caveats apply: no AllWISE cache, so "est. d ratio" is the scaled estimate and `passes_all` stays false.

| Target (tag) | Change | T1 (K) | i (°) | r1/r2 | k | e | χ²_red | rms (ppt) | eclipse bias σ (pri/sec) | est. d ratio |
|---|---|---:|---:|---|---:|---:|---:|---:|---|---:|
| J231201.40+532028.6 (`_gteffnoirr`) | Gaia Teff, reflection off | 9932 | 83.05 | 0.182 / 0.109 | 0.60 | 0 | **1.69** | 4.4 | **−2.1 / +1.9** | **1.02** |
| J223949.47+583254.4 (`_noirr2`) | reflection off, eccentric, k ≤ 2.5 | 8188 | 75.35 | 0.259 / 0.305 | 1.18 | 0.047 | 11.5 (was 17.4) | 2.5 | −8.5 / +4.0 | 0.52 |

- **J2312+53 now passes both light-curve checks** at the Gaia Teff with reflection off: χ²_red 1.69, bias −2.1/+1.9σ, est. d ratio 1.02. With J1419 and J1604, that makes three candidates through the light-curve stage. J2312 has W3/W4 excess at 5.1σ/12.3σ against the round-1 binary photosphere; its SED check needs recomputing with the new Teff once the AllWISE cache is available.
- **J1419 refit with 12 Nelder–Mead iterations (`_v2`) reaches a better minimum:** χ² 144.7 vs 210.4 (χ²_red 0.63), with i = 89.71°, r₁/r₂ = 0.0935/0.0465, T2/T1 = 0.998, e = 0.139. However, the **secondary-eclipse bias is +3.1σ**, just over the 3σ limit, as in the +10% Teff run (3.4σ). The round-1 "passes all" sat at a less converged point. J1419 is still the strongest candidate, but its light-curve pass is marginal; a small secondary-depth systematic is likely (T2/T1 ≈ 1, total secondary eclipse).
- J2239 keeps improving (χ²_red 245 → 17.4 → 11.5) but the primary core is still 8.5σ too shallow. The best fit now has k > 1 and i = 75°, a different geometry from the albedo-1 fits. Its est. d ratio of 0.52 is at TIC Teff.

### Cloud run 2026-10-06 (daily routine)

The same caveats apply: no AllWISE cache, so "est. d ratio" is the scaled estimate and `passes_all` stays false. The DD1.0 excess criteria and volunteer labels were not added: the DD1.0 label spreadsheet and the AllWISE columns they need are still not in the repo.

| Target (tag) | Change | T1 (K) | i (°) | r1/r2 | k | χ²_red | rms (ppt) | eclipse bias σ (pri/sec) | est. d ratio |
|---|---|---:|---:|---|---:|---:|---:|---|---:|
| J231201.40+532028.6 (`_gteffnoirrm10`) | Gaia Teff −10%, reflection off | 8939 | 84.42 | 0.185 / 0.098 | 0.53 | **1.64** | 4.4 | +1.4 / −1.3 | 0.87 |
| J231201.40+532028.6 (`_gteffnoirr`, 10-05) | Gaia Teff, reflection off | 9932 | 83.05 | 0.182 / 0.109 | 0.60 | 1.69 | 4.4 | −2.1 / +1.9 | 1.02 |
| J231201.40+532028.6 (`_gteffnoirrp10`) | Gaia Teff +10%, reflection off | 10925 | 83.56 | 0.184 / 0.104 | 0.56 | **1.78** | 4.1 | −1.3 / +1.2 | 1.16 |

- **J2312+53 is robust to ±10% in Teff:** both variants pass the light-curve checks (χ²_red 1.64/1.78, all biases < 1.5σ), r₁ stays at 0.18 and i at 83–84°, and the est. d ratio stays inside 0.6–1.8 (0.87–1.16).
- **J1419 with q fitted (`_v3`) does not help:** the Nelder–Mead stage ended at χ² 171.4 (q = 0.84, k at its lower bound 0.50), worse than the 167.8 the fixed-q `_v2` run reached at the same stage. Stopped during emcee at the cutoff. The +3.1σ secondary bias at `_v2` is not a mass-ratio problem.
- Stopped unfinished at the 12:00 UTC cutoff (one window per day), all in the Nelder–Mead stage: J1604 `_gteffm10` (best χ² 410.1 so far vs 409.3 converged at Gaia Teff; not yet known whether it passes), J0739 `_v2` (best 454.6 vs 454.7 in round 1: no improvement, so J0739 stays a fail). Grid caches are pushed.

### W3/W4 image check of the modelled objects (2026-10-16, Kyle's request)

Visual inspection of the 2′×2′ AllWISE atlas cutouts (`outputs/crossmatch/wise_cutouts/<designation>_wise.png`, SkyView, fetched 2026-10-02 on Kyle's Mac; the cloud container cannot reach IRSA or SkyView to refetch). The automated centring check (`wise_centring_tierA.csv`) passes all ten, and all ten have clean AllWISE flags (ccf 0, ext 0, W4 S/N ≥ 10). The images still separate them:

| Object | Fit status | W3 image (S/N, offset) | W4 image (S/N, offset) | Verdict |
|---|---|---|---|---|
| **J231201.40+532028.6** | passes all | compact, centred (38, 1.1″) | compact peak (15, 1.1″) on diffuse emission that extends S and E off the 2′ field | **possibly contaminated by extended dust** (10-26 wide-field check, `outputs/j2312_contamination/`): no neighbour can supply the W4 flux, but the star sits on a N–S 22 µm ridge (near/far sky ratio 0.82) |
| **J141909.42-565518.1** | passes all | compact, centred (16, 0.9″) | compact peak on the star (6, 2.2″), sits on moderate extended background to the SE | **plausible**: centred, but W4 is low-S/N against structured background |
| **J160415.99-562627.3** | passes all | weak compact source (8, 0.2″); a brighter star 40″ NE | **no distinct point source**: diffuse nebulosity fills the field, brightest near but not on the star (5, 3.1″) | **suspect**: the 9σ W4 excess may be nebular background, not a disk |
| J073937.23-363011.8 | fails LC | compact, centred (102) | compact, centred (30) | clean |
| J223553.38+500414.8 | fails LC | compact, centred (440) | compact, centred (26) | clean |
| J033226.58+520357.1 | fails LC | compact, centred (133) | centred peak (12, 0.6″) with diffuse halo | plausible |
| J024542.12+480837.8 | fails LC | compact, centred (92) | centred peak (21, 1.4″) on an elongated diffuse structure | plausible |
| J221843.61+544715.0 | fails LC | compact (9, 2.1″) on extended emission to the SE | compact, centred (11, 2.4″) | plausible |
| J223949.47+583254.4 | fails LC | compact (72); two stars 25″ S | centred peak (10, 0.8″), patchy background | plausible |
| J173224.94-364153.9 | fails LC | compact (6) in nebulosity | **no point source** (3, 2.4″): bright nebulosity | **fails**: W4 is background |

- **J1604 is the main change.** Its light-curve and SED fits pass, but the W4 image does not show a compact source at the star. The catalogue W4 (7.26 ± 0.09 mag) is probably a profile-fit measurement on top of nebulosity, so the 9σ "excess" over the binary photosphere is not secure. Its W3 excess (3.2σ) is below the 5σ requirement. J1604 is demoted from "passes all checks" to **"passes the fits, W4 excess suspect (nebular)"**.
- J1732's W4 is nebular as well. It already fails the light curve.
- The automated 4″ centring test missed both, because a nebulous peak can sit within 4″ of the star. A diffuseness measure would catch them, for example the ratio of W4 flux in a 12″ aperture to that in a 12–30″ annulus. That needs the FITS cutouts, which need IRSA or SkyView access.
- **Not verified:** these are visual judgements on display-stretched PNGs, not photometry. Higher-resolution W4 data (unWISE or Spitzer MIPS 24 µm, if any) would settle J1604.

### Cloud run 2026-11-06 (daily routine)

| Object | Check / fit | χ² (≈ χ²_red) | Key result | Status |
|---|---|---:|---|---|
| J2312 | S16 fixed time offset scan (−1 to −7 min) | 4538.9 (7.15) at −4 min | Δχ² −83 vs no offset; NM 120 evals found nothing lower | geometry unchanged; light-curve work done |

### Cloud run 2026-11-05 (daily routine)

| Object | Check / fit | χ² (≈ χ²_red) | Key result | Status |
|---|---|---:|---|---|
| J2312 | timing re-check at quadratic LD | S57 primary 396 → 307 | ingress −2.39σ → −1.95σ; S17/S57 shifts ≈ 0 | ~20% of ingress residual removed |
| J2312 | emcee 16×10 at quadratic LD (`_mcldq`) | 4621.7 (7.28) | q 0.598 ± 0.007, incl 82.91, k 0.561, T₂/T₁ 0.936 | agrees with linear-LD chain |
| J1108−56 | eccentric Roche, e and ω pinned to secondary phase 0.258 | 7547.3 (31.6) | secondary bias +16σ | worse; **parked** |

### Cloud run 2026-11-04 (daily routine)

| Object | Check / fit | χ² (≈ χ²_red) | Key result | Status |
|---|---|---:|---|---|
| J2312 | quadratic LD grid (8 points, fixed geometry) | 4643–4882 (linear 0.35: 4764) | valley along u1+u2 ≈ 0.4–0.5 | quadratic preferred |
| J2312 | refit at quadratic LD (0.10, 0.30), P 6.8494934 d | 4621.7 (7.28) | incl 82.90, k 0.561, T₂/T₁ 0.937, q 0.603 | new best; geometry unchanged |
| J1108−56 | eccentric Roche + free l3 | 4864.3 (20.4) | l3 0.034, e 0.37, q 0.76; secondary bias +23σ | fails |
| J1108−56 | eccentric Roche, q fixed 1.30 | 7119.2 (29.7) | secondary bias +20σ | worse |

### Cloud run 2026-11-03 (daily routine)

| Object | Check / fit | χ² (≈ χ²_red) | Key result | Status |
|---|---|---:|---|---|
| J2312 | emcee 16×10 at P 6.8494934 d (`_mcP2`) | 4764.4 (7.50) | q 0.596 (+0.012/−0.009), incl 82.91, k 0.560, T₂/T₁ 0.935 | geometry unchanged by the period fix |
| J2312 | timing re-check at the new period | — | S17 +0.3, S57 −0.3 min (≈ 0); S16 −5.1 min (S16 primary has a data gap) | period verified; S16 systematic |
| J2312 | linear LD 0.25 / 0.35 / 0.45 (fixed geometry) | 4874 / 4764 / 5042 | best ≈ 0.33 | LD does not explain S57 ingress |
| J1108−56 | eccentric Roche, final (ntri 1500) | 5115.8 (21.4) | e 0.330, ω 152°, q 0.73; JHKW1 χ² 3.6, d_phot/d_Gaia 0.82; W3 11.8σ, W4 15.5σ | SED passes; light curve fails (secondary bias +24σ) |

### Cloud run 2026-11-02 (daily routine)

| Object | Check / fit | χ² (≈ χ²_red) | Key result | Status |
|---|---|---:|---|---|
| J2312 | per-sector timing scan (`persector_timing.py`) | per-sector shifts S16 +1.8, S17 +5.0, S57 −4.1 min | dP −3.69e-5 ± 0.47e-5 d → P 6.8494934 d | **verified** |
| J2312 | Roche + reflection at P 6.8494934 d, dt0 −4.09 min | 4764.4 (7.50, 649 bins) | was 4981.9 (7.86); NM 75 evals found nothing lower | new best |
| J1108−56 | eccentric Roche, start 2 of 3 | 5692.9 (≈ 24) | e 0.334, ω 151°, q 0.76, incl 81.2°, k 0.201, T₂/T₁ 0.330 | best so far; start 3 not competitive (49,092) |
| J0009+58 | WISE colours, α, f_IR, CMD | — | Class II (W1−W2 0.553, W2−W3 1.176; α −1.12); f_IR 0.05–0.07; 1.5 mag above MS | AA Tau-type dipper (inferred); needs spectrum |

### Cloud run 2026-11-01 (daily routine)

| Object | Fit | χ² (≈ χ²_red) | Key parameters | Status |
|---|---|---:|---|---|
| J2312 | per-sector Roche + reflection, emcee 16×15 | 4981.9 best (7.86) | q 0.597 (+0.009/−0.007), incl 82.89, k 0.561, T₂/T₁ 0.936 | stable |
| J1108−56 | eccentric Roche, start 1 of 3 | 6883 (≈ 29) | e 0.288, ω 136°, q 1.30, incl 81.7°, k 0.205, T₂/T₁ 0.325 | heartbeat-like; starts 2–3 pending |
| J2048+49 | eccentric Roche, start 1 of 3 | 5966 (≈ 36) | e 0.62, ω 82°, q 0.78 | worse than spherical (20.3); parked |

### Cloud run 2026-10-31 (daily routine)

| Object | Check / fit | Result | Status |
|---|---|---|---|
| J2312 | SED with Roche radii (q 0.602) | JHKW1 χ² 1.8; d_phot/d_Gaia 0.89–1.08 for M1 2.0–3.5 (0.96 at 2.5); R1 4.43, R2 2.48 R☉ | passes; both stars evolved (inferred) |
| J2312 | emcee 16×8 on per-sector fit | q 0.594 (+0.012/−0.006), incl 82.90, k 0.560, T₂/T₁ 0.936 | short chain |
| J2048+49 | dip vs aperture (1–3 px) | dip/primary 0.07–0.12, no growth with aperture | dip on target; unfitted |
| J1108−56 | hump vs aperture; eccentric Roche PHOEBE | hump +4.5–9 ppt at phase 0.12, on target; χ² 72,770 → 18,993 (e 0.275, ω 122°, q 0.96) | heartbeat-like; fit not converged |

### Cloud run 2026-10-30 (daily routine)

| Object | Model | Best χ²_red | Key parameters | Status |
|---|---|---:|---|---|
| J2312 | Roche + reflection, q free | 7.86 (648 bins, per-sector) | q 0.602, incl 82.89°, r_sum 0.2866, k 0.561, T₂/T₁ 0.937; R1 4.42, R2 2.48 R☉ (M1 2.50 assumed) | best so far; q–Teff tension open |
| J2048+49 | PHOEBE, e sin ω 0.45–0.85 | 119.9 | e sin ω 0.495 | worse than 10-29 (20.3) |
| J2048+49 | PHOEBE, e sin ω 0.62–0.72 | 193.7 | e ≈ 0.67 | fails; broad dip phase-locked but unexplained |
| J1108−56 | PHOEBE, Gaia Teff 18,238 K | 300.7 | incl 87.1°, k 0.505 | fails; d_phot/d_Gaia 0.27 |

### Cloud run 2026-10-29 (daily routine)

**Per-sector fit status (white-noise χ²_red):**

| Object | Model | Best χ²_red | Key parameters | Status |
|---|---|---:|---|---|
| J2312 | Roche + reflection, q 0.6 | 7.98 (648 bins) | incl 82.87°, r_sum 0.2865, k 0.560, T₂/T₁ 0.937 | q profile minimum at q ≈ 0.6 (0.4: 9.19; 0.5: 8.23; 0.7: 8.10; 0.8: 8.21; 0.9: 8.38; 1.0: 8.53) |
| J1604 | Roche, eccentric | 7.81 (966 bins) | incl 86.14°, r_sum 0.386, k 0.801, e cos ω 0.062 | final; W4 nebular |
| J1604 | same + smearing S12/S39, linear LD 0.25 (`_persectorffi_smear_ld025`, 11-28; not converged) | 7.22 (966 bins) | incl 85.87°, r_sum 0.384, k 0.796, e cos ω 0.062 | timing flat (±1 min), so no period error; LD 0.35 / 0.45 give 7.84 / 8.67; in-eclipse shape residuals remain; W4 nebular |
| J1604 | same, q free (`_persectorffi_smear_ld025q`, 11-29; not converged) | **6.64** (966 bins) | incl 85.60°, r_sum 0.385, k 0.775, q 0.603, e cos ω 0.062 | Δχ² −480 vs fixed q 0.8 over the same 100 evals (6779.0); LD 0.20 at q 0.8: 6.81; still fails; W4 nebular |
| J1604 | q free, continued, LD 0.15 / 0.20 / 0.25 (`_persectorffi_smear_ld0{15,20,25}q2`, 11-30) | **6.42** / 6.43 / 6.47 (966 bins) | incl 85.47°, r_sum 0.385, k 0.772, q 0.66 (0.61 / 0.57), e cos ω 0.062 | plateau: last 25 evals gain 0–22; < 5 would need χ² < ~4800; parked (W4 nebular) |
| J1419 | sphere, eccentric, per-eclipse cubic baseline, P 16.6338312 d, LD 0.25 (`_persectorffi_lb3_pc_ld025`, 11-27) | **2.49** (617 bins) | incl 90.05°, r_sum 0.1424, k 0.515, T₂/T₁ 1.004, e cos ω 0.1346, e sin ω 0.037 | **passes < 5** (was 137.3 on 10-28, 7.35 on 11-26); baseline-order dependent; SED unchanged (W4 2.88×, 8.5σ) |
| J2048+49 | PHOEBE grid, sector consensus | 20.3 (165 dof) | incl 65.7°, T₂/T₁ 0.38 | fails: broad dip at phase 0.54 not fitted; d_phot/d_Gaia 1.93 |

New tier-B FFI light curves: J2048+49 (P 3.235309 d, 8 sectors, depths 2.09% / 0.42–0.65% broad) and J1108−56 (P 4.877495 d, 7 sectors, primary 3.58%, no secondary). Details: `docs/DAILY_LOG.md` 2026-10-29.

### Cloud run 2026-10-28 morning (daily routine)

| Object | Fit | evals | χ²_red per-sector / shared | Depth scales | incl | k | T₂/T₁ | q |
|---|---|---:|---|---|---:|---:|---:|---:|
| J2312 | Roche + reflection, final (`_rocheirr_q0.8`) | 300 + 2 × 150 | **8.21** / 9.17 | 0.995–1.007 | 82.93 | 0.638 | 0.939 | 0.8 (fixed; 0.6 → 13.5, 1.0 → 15.6) |
| J1604 | `_persectorffi3` (stopped, nearly converged) | 455 total | 7.81 / – | – | 86.14 | 0.801 | 0.977 | 0.8 |

**New tier-B EBs: W3/W4 image check.** Plausible: J1108−56, J2048+49 (weak). Compact but free-free favoured: J2110+47. Suspect (nebular): J0612+09, J1710−44. No source: J1220−62. Details are in `docs/DAILY_LOG.md` 2026-10-28 (morning).

**J0009+58 (class D):** dips are absent in S57–S58 and off-ephemeris in S77/S84/S85, so it is not an EB. It is a dipper candidate.

**J1122:** FFI aperture photometry is unusable (crowded; depths 12–84%), so it needs QLP or SPOC light curves.

### Cloud run 2026-10-28 (daily routine)

**J2312: the out-of-eclipse curvature is ellipsoidal variation.** The per-sector fitter used spherical stars for P > 3 d, which have none (`src/checks/ffi_continuum_check.py`, `src/checks/ooe_model_curves.py`; `outputs/candidates/J231201.40+532028.6/ffi/*_continuum_check.*`):
- Out-of-eclipse cos 4πφ amplitude a₂ (ppt), by sector and detrending (current / linear / median): S16 −4.09 / −3.87 / −3.84, S17 −4.96 / −5.06 / −4.85, S57 −3.93 / −3.99 / −4.37 (errors 0.02–0.15).
- PHOEBE at the `_persectorffi2` parameters: sphere −0.04, Roche −5.28, Roche + reflection −4.17.

| Object | Fit | Sectors | evals | χ²_red per-sector / shared | Depth scales | incl | k | T₂/T₁ | e sin ω |
|---|---|---|---:|---|---|---:|---:|---:|---:|
| J2312 | `_persectorffiroche` (Roche, no reflection; stopped) | 16, 17, 57 | 300 | 11.47 / – | – | 83.24 | 0.723 | 0.939 | −0.0026 |
| J2312 | `_persectorffirocheirr` (Roche + reflection; stopped) | 16, 17, 57 | 300 | **8.21** / – | – | 82.93 | 0.638 | 0.939 | 0.0043 |
| J1604 | `_persectorffi2` (resumed) | 12, 39, 65, 102, 103 | 180 (+100) | 7.86 / 11.13 | 0.979–1.011 | 86.28 | 0.792 | 0.978 | −0.013 |
| J1419 | `_persectorffi2` (2nd start) | 11, 38, 65, 99–102 | 180 | 137.3 / 148.2 | 0.993–1.011 | 89.41 | 0.486 | 1.019 | 0.036 |
| J1419 | `_persectorffi_lb` (11-25; per-eclipse linear baseline, ±0.08 phase windows) | 11, 38, 65, 99–102 | 150 | 15.66 / 17.31 | 0.995–1.005 | 89.60 | 0.494 | 1.018 | 0.029 |
| J1419 | `_persectorffi_lb2` (11-25; per-eclipse quadratic baseline) | 11, 38, 65, 99–102 | 150 | 8.76 / 9.75 | 0.994–1.003 | 89.87 | 0.500 | 1.017 | 0.028 |
| J1419 | `_persectorffi_lb2_ld025` (11-26; linear LD 0.25) | 11, 38, 65, 99–102 | 150 | 7.83 / 8.94 | 0.994–1.003 | 90.04 | 0.515 | 1.003 | 0.035 |
| J1419 | `_persectorffi_lb2_q` (11-26; q free → 0.865) | 11, 38, 65, 99–102 | 150 | 8.77 / 9.76 | 0.995–1.003 | 89.90 | 0.501 | 1.017 | 0.027 |
| J1419 | `_persectorffi_lb2_pc_ld025` (11-26; P 16.6338312 d, LD 0.25) | 11, 38, 65, 99–102 | 150 | 7.35 / 8.44 | 0.995–1.003 | 89.88 | 0.515 | 1.004 | 0.037 |
| J1419 | `_persectorffi_lb2_pc_ld2015` / `_ld2035` (11-27; secondary LD 0.15 / 0.35) | 11, 38, 65, 99–102 | 150 | 7.38 / 7.33 | 0.994–1.003 | 89.98 / 89.88 | 0.516 / 0.515 | 1.003 / 1.004 | 0.037 |
| J1419 | `_persectorffi_lb2_pc_quad` (11-27; quadratic LD 0.15, 0.20) | 11, 38, 65, 99–102 | 150 | 7.34 / 8.50 | 0.994–1.003 | 90.12 | 0.516 | 1.006 | 0.035 |
| J1419 | **`_persectorffi_lb3_pc_ld025`** (11-27; **cubic** per-eclipse baseline; adopted) | 11, 38, 65, 99–102 | 150 + emcee 16×10 | **2.49 / 3.60** | 0.995–1.003 | 90.05 +0.03/−0.03 | 0.515 +0.002/−0.003 | 1.004 +0.003/−0.001 | 0.037 |
| J1419 | `_persectorffi_lb4_pc_ld025` (11-27; quartic baseline, check) | 11, 38, 65, 99–102 | 150 | 2.37 / 4.25 | 0.993–1.004 | 90.10 | 0.515 | 1.003 | 0.037 |

J1419 (11-25, verified): the 137.3 came from sector-to-sector baseline offsets and slopes (up to ±3.9 ppt/d) left by per-orbit detrending. `src/checks/local_eclipse_baseline.py` fits a polynomial to each eclipse's out-of-eclipse points (|Δφ| > 1.3 half-widths, within ±0.08) and keeps only the windows (16,753 of 56,697 points; 4 one-sided events dropped). The geometry barely moves (incl 89.41 → 89.87°, k 0.486 → 0.500, T₂/T₁ 1.019 → 1.017), and the SED check with the new radii (R₁ 4.58, R₂ 2.29 R☉, q 0.8 assumed) is unchanged: JHKW1 χ² 0.09, d_phot/d_Gaia 0.92, W4 2.88× (8.5σ). Exposure smearing for S11/S38 changes χ² by < 1% (9363.5 vs 9307.7 without). Remaining residuals are ±3σ antisymmetric structure at primary ingress/egress in S38/S65 (inferred: limb darkening or timing).

J1419 (11-26, verified): per-sector timing on `_lb2` gives shifts from −19.5 min (S11, 2019) to +2–3 min (S99–S102, 2025) that a linear ephemeris absorbs: **dP +9.81e-5 ± 1.0e-5 d** (χ² 2.4 for 7 sectors), so the catalog period 16.6337331 d was 8.5 s short. At P 16.6338312 d re-timing leaves S38–S102 within −0.2 to +3.5 min, with S11 (30-min cadence) at +10.8 min (residual dP −2.7e-5 ± 1.3e-5 d, 2σ). LD scan at the corrected period: u 0.20 / 0.25 / 0.30 → χ² 4430.9 / **4379.6** / 4571.8; at the old period 0.15 / 0.25 / 0.35 / 0.45 → 5050.3 / 4682.9 / 5235.7 / 6705.1. Freeing q (→ 0.865) gains only Δχ² 0.8, so the light curve does not constrain q. SED with the adopted radii (R₁ 4.54, R₂ 2.34 R☉, q 0.8 assumed): JHKW1 χ² 0.09, d_phot/d_Gaia 0.92, W4 2.88× (8.5σ). In the timing scan, the secondary-eclipse windows carry most of the remaining χ² (e.g. S100: 5350 of 6082).

J1419 (11-27, verified): per-star or quadratic limb darkening changes nothing (χ² 4369.0–4397.0 vs 4379.6). The baseline order does: per-eclipse baselines of order 1 / 2 / 3 / 4 give χ²_red 15.7 / 7.35 / **2.49** / 2.37 at the same geometry (incl 90.0 ± 0.1°, k 0.515, T₂/T₁ 1.004), so the remaining χ² was baseline curvature, and it levels off at cubic. The in-eclipse point-level χ² from `persector_timing.py` also falls from quadratic to cubic (primary windows 2207 → 1338, secondary 15,916 → 14,504, summed over sectors), so the gain is not only in the out-of-eclipse bins the baseline is fitted to (inferred: the baseline also corrects the in-eclipse level). Timing with the cubic baseline stays flat (S38–S102 within −0.7 to +3.6 min, S11 +7.8; residual dP −2.5e-5 ± 1.2e-5 d). Emcee 16×10 (χ² scale 2.49, acceptance 0.38): incl 90.05 +0.027/−0.033, r_sum 0.1424 +0.0004/−0.0004, k 0.5146 +0.0017/−0.0030, T₂/T₁ 1.004 +0.003/−0.0014, e cos ω 0.1346 ± 0.0001, e sin ω 0.0369 +0.0017/−0.0012 (short chain, indicative). SED with these radii (R₁ 4.54, R₂ 2.34 R☉; q 0.8 assumed): JHKW1 χ² 0.09, d_phot/d_Gaia 0.92, W4 2.88× (8.5σ). **J1419 now passes the photon-noise light-curve criterion**, with the caveat that it rests on a cubic baseline per eclipse.

The Roche runs were stopped at the window cutoff; neither improved after eval ~150. Their parameters are in `_persector<tag>_partial.json`, and no depth scales were written.

**Tier-B objects without a catalogue period** (`outputs/candidates/tierB_tess/noperiod/`, `src/checks/bls_ffi.py`). BLS was run on FFI light curves, 2 sectors each, and every fold was classed by eye:

| Class | N | Objects |
|---|---:|---|
| E detached eclipses at the BLS period | 6 | J1710−44 (6.8638 d, 12%, secondary at φ 0.39), J1220−62 (10.040 d, 9% / 6%), J1108−56 (4.8776 d, 3.5%), J0612+09 (2.5213 d, 2%), J2110+47 (12.146 d, 1.4%, secondary at φ 0.33), J2048+49 (3.2350 d, 1.5%) |
| C close binary | 1 | J0701−13 (3.755 d) |
| P eclipses seen, period unknown | 6 | J0731−22, J0605+22, J0947−56, J1127−61; J0813−38 and J0820−62 (single dips at sector edges, possibly systematic) |
| V variable, not eclipse-like | 9 | |
| N no clear signal | 8 | |

The BLS S/N uses white noise and is inflated by red noise, so the by-eye class is the one to use.

**J0009+58 reclassified D (dipper-like):**
- Its dips recur near the 4.2922 d catalogue period (O−C within ±5 h for 7 of 10), but depths vary 4.4–9.7% from cycle to cycle and each dip lasts 0.6–1.3 d. There is no secondary.
- The SED is a K star (Teff 4513 K) with a near-IR excess from W1 (JHKW1 χ² 820 against the photosphere), W2 26σ, and W4 74× the photosphere.
- AllWISE W3/W4 show a compact source on flat sky (near/far ratio 0.98).
- **Interpretation, not proven:** an AA Tau-type dipper, a young star occulted by its own inner disk, rather than an EB.

**Tables.** `src/crossmatch/add_tess_ffi_check.py` adds `tess_ffi_class` and `tess_ffi_note`, and appends " (TESS)" to the grade for classes E and C. Run order: `add_dd1_criteria.py`, then `add_tess_ffi_check.py`, then `make_tables.py`. Grades now: 43 B (TESS), 1 B+ (TESS), 3 B− (TESS). Tier-B objects whose only failed check was `multi_survey` and are now TESS-confirmed: J2143+51, J2104+50, J0408+32 (B+), J0851−41, J0924−46, J0323+51, J0738−22, J0707−09, J0654−01.

### Cloud run 2026-10-27 (daily routine)

**Per-sector dilution fits on uniform FFI photometry** (AWS TESScut cubes; `outputs/candidates/<des>/ffi/`; white-noise errors):

| Object | Sectors | evals | χ²_red per-sector / shared | Depth scales | incl | k | T₂/T₁ |
|---|---|---:|---|---|---:|---:|---:|
| J2312 `_persectorffi` | 16, 17, 57 | 600 | 121.5 / 121.2 | 0.996–1.006 | 83.48 | 0.640 | 0.953 |
| J1419 `_persectorffi` | 11, 38, 65, 99–102 | 200 | 137.8 / 148.6 | 0.993–1.011 | 89.39 | 0.486 | 1.019 |
| J2312 `_persectorffi2` (2nd start) | 16, 17, 57 | 200 | 120.7 / 120.4 | 0.996–1.006 | 83.04 | 0.672 | 0.948 |
| J1604 `_persectorffi` (not converged) | 12, 39, 65, 102, 103 | 100 | 8.06 / 11.26 | 0.979–1.011 | 86.27 | 0.778 | 0.978 |

The sector-to-sector eclipse depth differences in the QLP/SPOC products (up to ~3% for J2312) are absent in the FFI photometry, so they were product artefacts. The remaining χ² is mostly out-of-eclipse structure; see `docs/DAILY_LOG.md` 2026-10-27.

**Tier-B TESS check** (`outputs/candidates/tierB_tess/tierB_tess_eclipse_check.csv`). Of 87 checked, the by-eye classes are:

| Class | N |
|---|---:|
| E detached eclipses | 30 |
| C close-binary-like continuous | 10 |
| P eclipses seen, period/fold needs work | 5 |
| V variable, not eclipse-like | 5 |
| N no signal / too faint / systematics | 37 |

The 30 class-E objects are now TESS-confirmed EBs: J0323+51, J0325+31, J0454−67, J0505−68, J0537−66, J0546−70, J0654−01, J0707−09, J0719−24, J0738−22, J0838−46, J0857−48, J0924−46, J0924−05, J1022−62, J1129−59, J1207−60, J1246−65 (both), J1251−57, J1955+25, J2041+46, J2104+50, J2130+57, J2143+51, J2250+60, J2308+59, J2325+61, J2330+66 and J2351+60. Their IR excess and W3/W4 images still decide candidacy.

### Cloud run 2026-10-26 (daily routine)

**J1122 sensitivity of the companion size to the assumed third light.** Nelder–Mead fits with the prior on the mean depth scale (σ 0.05), started from `_psl3b`; ntri 1500; 578 dof:

| l3 | Run | χ² (χ²_red) | Mean b | incl | r_sum | k | R₁ / R₂ (R☉) |
|---:|---|---:|---:|---:|---:|---:|---|
| 0.25 | `_psl3lo2` (started from the l3 0.50 fit) | 808.0 (1.40) | 0.961 | 84.4 | 0.178 | 0.110 | 2.74 / 0.30 |
| 0.367 | `_psl3b` (10-22, TIC) | 806.1 (1.39) | 0.975 | 84.4 | 0.179 | 0.118 | 2.74 / 0.32 |
| 0.50 | `_psl3hi` | 797.1 (1.38) | 0.965 | 84.5 | 0.180 | 0.136 | 2.71 / 0.37 |

- **Verified:** over l3 = 0.25–0.50, k changes only from 0.110 to 0.136, so R₂ stays at 0.30–0.37 R☉. The small-companion result does not hinge on the exact TIC value.
- **Verified:** χ² mildly prefers more dilution (Δχ² = 11 from l3 0.25 to 0.50). This is the same direction as the free-dilution fits, which want 85–94%.
- The first l3 = 0.25 run (`_psl3lo`, started at the TIC solution) never moved from its start in 386 evaluations (χ² 817.2, mean b 0.84). That was a Nelder–Mead stall: the second start reached 808.0.

**J1122 TIC-prior emcee extended to 180 steps** (`_mcl3`, resumed from 120 saved steps). Steps 90–180 kept:
- k = 0.125 (+0.004/−0.005), the same as at 120 steps.
- incl = 82.7 (+1.1/−0.7) and r_sum = 0.201 (+0.010/−0.014), both drifting: incl has gone from 83.7 for steps 60–120 to 82.3 for steps 135–180.
- R₂ = 0.38 (0.35–0.41) R☉.
- τ is now 14–23 steps (N/τ ≈ 8), so it is **still not converged**. The drift is in incl and r_sum, not in k.

### Cloud run 2026-10-25 (daily routine)

**J1122 emcee extended from 60 to 120 steps** (same three runs, resumed from the 10-24 `chainpart` checkpoints; **verified:** all three logged "resuming ... (60 saved steps)"). Steps 60–120 kept. R from sma 17.09 R☉, computed per sample:

| Run | incl | r_sum | k | R₁ / R₂ (R☉) | Depth scale S10 / S11 / S37 | acc | τ (steps) |
|---|---|---|---|---|---|---:|---|
| `_mcfreea` free dilution | 90.6 +3.2/−2.0 | 0.181 +0.019/−0.008 | 0.400 +0.21/−0.049 | 2.16 / 0.90 (0.77–1.25) | 0.77 / 1.18 / 1.05 | 0.40 | 9.5–13.3 |
| `_mcfreeb` free dilution | 84.8 +0.8/−0.7 | 0.195 +0.010/−0.008 | 0.319 +0.047/−0.050 | 2.53 / 0.81 (0.69–0.91) | 0.77 / 1.18 / 1.05 | 0.50 | 9.5–13.4 |
| `_mcl3` TIC l3 0.367, σ 0.05 | 83.7 +0.4/−1.3 | 0.189 +0.016/−0.006 | 0.125 +0.004/−0.005 | 2.88 / 0.36 (0.34–0.39) | 0.80 / 1.16 / 1.04 | 0.36 | 11.3–14.5 |

- **Not converged (verified):** the autocorrelation time τ grew from about 6 (at 60 steps) to 10–15. So the chains are only about 8–9 τ long, against emcee's recommended ≥ 50 τ. The ranges are still indicative only.
- **Free dilution is weakly constrained (verified):** the two free chains now overlap (k medians 0.40 and 0.32). `_mcfreea` has a long tail to high k: the 84th percentile is 0.61, and at the end one walker sits at 1.32 and two at about 0.7. So the "two modes" of 10-24 are better read as one broad, poorly constrained region spanning k ≈ 0.27–0.6+, plus a high-k tail.
- **TIC prior is stable (verified):** with the TIC dilution prior, k = 0.125 (+0.004/−0.005) and R₂ ≈ 0.36 R☉. The medians for steps 60–90 and 90–120 agree (0.125 / 0.125), and all walkers end at 0.11–0.13.
- **Depth scales (verified):** unchanged from 10-24 to within 0.01 in all runs.

### Cloud run 2026-10-24 (daily routine)

**J1122 per-sector emcee** (sectors 10, 11, 37; 589 bins; 578 dof; ntri 1500; 12 walkers × 60 steps, second half kept; χ² scaled by χ²_red). These are the three 10-23 runs, rerun in full. Medians with 16–84% ranges; R from sma 17.09 R☉ (R₁ = sma·r_sum/(1+k), R₂ = k·R₁, computed from the medians):

| Run | Start χ² (χ²_red) | incl | r_sum | k | T₂/T₁ | Depth scale S10 / S11 / S37 | R₁ / R₂ (R☉) | acc |
|---|---:|---|---|---|---|---|---|---:|
| `_mcfreea` free dilution, from k 0.39 | 765.9 (1.33) | 90.2 +3.0/−1.6 | 0.178 +0.015/−0.006 | 0.405 +0.052/−0.035 | 0.633 +0.008/−0.021 | 0.77 / 1.18 / 1.05 | 2.17 / 0.88 | 0.55 |
| `_mcfreeb` free dilution, from k 0.26 | 769.5 (1.33) | 84.9 +0.7/−0.6 | 0.193 +0.008/−0.007 | 0.286 +0.050/−0.038 | 0.618 +0.011/−0.017 | 0.77 / 1.19 / 1.05 | 2.56 / 0.73 | 0.55 |
| `_mcl3` l3 0.367, prior σ 0.05 | 806.1 (1.39) | 84.2 +0.3/−0.5 | 0.183 +0.005/−0.005 | 0.122 +0.008/−0.005 | 0.614 ± 0.014 | 0.80 / 1.16 / 1.04 | 2.79 / 0.34 | 0.51 |

- **Verified:** the two free-dilution chains stay in separate modes (k 0.41 vs 0.29, incl 90° vs 85°) at almost the same χ² (Δχ² 3.6). So the free-dilution posterior is at least bimodal, and each chain's range understates the real k uncertainty. Free dilution allows k ≈ 0.25–0.46.
- **Verified:** with the TIC dilution prior, k = 0.122 (+0.008/−0.005), R₂ ≈ 0.34 R☉. This is far from the free-dilution modes.
- **Verified:** the depth scales are robust across all three runs: S10 0.77–0.80, S11 1.16–1.19, S37 1.04–1.05 (±0.01–0.04).
- **Caveat (assumed adequate, not tested):** 60 steps with 12 walkers is short. The chains were not checked for convergence (no autocorrelation time, 30-step burn-in). Treat the ranges as indicative.
- The checkpoint/resume code wrote `chainpart` files every 5 steps. Resume itself was not exercised, because nothing was killed.

### Cloud run 2026-10-23 (daily routine)

**Fitter addition** (`src/pipeline/fit_per_sector_dilution.py`): `--walkers N --steps M` runs a final emcee step from the optimum. χ² is scaled by max(1, χ²_red), the depth scales are stored as blobs, and the percentiles are written to the result JSON. The chain is now checkpointed every 5 steps to `{name}_persector_chainpart{tag}.npz`, and a rerun with the same tag resumes from it.

**J1122 emcee runs lost.** Three 12-walker × 60-step runs (ntri 1500, `--no-smear`) were started at about 07:56 UTC:
- `_mcfreea` (free dilution, from the k 0.39 solution);
- `_mcfreeb` (free dilution, from the k 0.26 solution);
- `_mcl3` (l3 0.367, prior σ 0.05, from `_psl3b`).

A container restart at about 09:05 UTC killed all three at step 20/60 (acceptance 0.57–0.63). No chain was saved, because checkpointing was added only after the restart. Following the one-window rule, they were not relaunched. The `_mc*` JSON and PNG files only hold the start-point evaluation, which reproduces the 10-21/10-22 optima exactly (`_mcl3`: χ² 806.1, χ²_red 1.39, depth scales 0.82 / 1.12 / 1.06). **No new uncertainties today.**

### Cloud run 2026-10-22 (daily routine)

**Fitter additions** (`src/pipeline/fit_per_sector_dilution.py`):
- `--eccentric` fits ecosw/esinw.
- Sectors with cadence > 5 min are averaged over the exposure (3 sub-exposures); `--no-smear` turns this off.
- `--l3 L` sets the model's third light, and `--scale-prior SIG` adds a penalty that pulls the mean per-sector depth scale towards 1. Together they mean "on average the model's l3 is right".
- The model is now normalised to 1 out of eclipse before the affine fit, so the depth scales are relative to the model's own dilution.
- **Regression (verified):** χ² at the injection truth is 703.8, and J1122's best fit gives 765.9, both as on 10-21.
- **Exposure smearing for J1122:** χ² 765.9 → 765.7 at its best fit, so it is negligible for its 5–6 h eclipse with 30-min cadence. It also triples the model points, so the J1122 runs below use `--no-smear`.

**Prior injection test** (l3 = 0, prior σ 0.05, from perturbed start). Recovered incl 88.7° (true 89.5), r_sum 0.136 (0.134), k 0.313 (0.320), T₂/T₁ 0.590 (0.590). Depth scales came back as 0.707 / 1.389 / 0.905 (true 0.70 / 1.40 / 0.90), with mean b 1.049 and χ²_red 1.22. **Verified:** the prior code works and doesn't bias the geometry.

**J1122 with the TIC dilution prior.** l3 = 0.367 (from TIC contamination ratio 0.58), prior σ 0.05, ntri 1500, 578 dof, sma 17.09 R☉:

| Start | χ² (χ²_red) | Depth scale S10 / S11 / S37 | incl | r_sum | k | T₂/T₁ | R₁ / R₂ (R☉) |
|---|---:|---|---:|---:|---:|---:|---|
| free-dilution solution, k 0.39 | 815.3 (1.41) | 0.82 / 1.10 / 1.08 | 93.7 (≡ 86.3) | 0.160 | 0.115 | 0.636 | 2.45 / 0.28 |
| free-dilution solution, k 0.26 | 806.1 (1.39) | 0.82 / 1.12 / 1.06 | 84.4 | 0.179 | 0.118 | 0.634 | 2.74 / 0.32 |
| `_7sector` result | 848.7 (1.47) | 0.85 / 1.07 / 1.09 | 89.5 | 0.151 | 0.107 | 0.651 | 2.33 / 0.25 |
| free dilution, no prior (10-21, best) | 765.9 (1.33) | 0.77 / 1.18 / 1.05 | 89.6 | 0.174 | 0.389 | 0.633 | — |

- **Verified:** with the TIC dilution, all three starts converge to a small companion: k = 0.11–0.12, R₂ ≈ 0.25–0.32 R☉ (R₁ 2.3–2.7 R☉).
- **Verified:** the free-dilution solutions from 10-21 need far more dilution than TIC gives. Evaluated with l3 = 0, their mean depth scale is 0.06 (k 0.39) and 0.15 (k 0.26). That means 85–94% of the light would come from other stars, against 37% from TIC. Those solutions are probably unphysical (inferred).
- The TIC prior costs Δχ² = 40–83 against the free-dilution fits. So either the TIC contamination is underestimated, or the remaining misfit is model-limited (inferred; not separable with 3 sectors).
- Sector 10's depth is about 0.82× and sector 11's about 1.10× the mean in every fit, so per-sector dilution is needed either way.
- **Per-sector plot** (new, `outputs/candidates/J112238.89-592027.5/J112238.89-592027.5_persector_psl3b_plot.png`; the script now writes one per run):
  - Sector 11 has **no points at the bottom of the primary eclipse**, only ingress and egress, so its 1.10–1.18 depth scale is an extrapolation.
  - Sectors 10 and 37 each have only about 2 bins at primary minimum.
  - The k ≈ 0.11 model gives a flat-bottomed (total) secondary eclipse. Sector 37's secondary looks rounder and about 0.5 ppt deeper at mid-eclipse (residuals −1 to −2σ), which mildly disfavours the small-companion solution (visual, not quantified).
- **Inferred:** the light curve alone doesn't fix J1122's radii. Under the TIC dilution the companion is small (k ≈ 0.11). The 7-sector fit's k = 0.34 depended on its fitted l3 = 0.16.

### Cloud run 2026-10-21 (daily routine)

**Per-sector dilution fitter** (`src/pipeline/fit_per_sector_dilution.py`, new):
- Each TESS sector is binned on its own, on the candidate's adaptive phase bins. The errors are white noise: std/√n per bin, floored at the sector's median bin error.
- PHOEBE is evaluated at each sector bin's mean phase.
- Each sector gets its own affine map, flux_s = a_s + b_s · model, solved by linear least squares inside the Nelder–Mead objective. b_s / mean(b) is the sector's relative eclipse-depth scale.
- The free geometry is incl, dt0, r_sum, k and T₂/T₁. Global l3 is degenerate with the affine terms and is not fitted.
- Only J1122 has per-sector points in the repo: `outputs/j1122_tess_multisector_s10_s11_s37/` (sectors 10, 11 and 37; 5,625 points; 589 sector-bins).

**Injection test** (`src/checks/persector_injection.py`). A synthetic J1122 light curve on the real time stamps, with injected depth scales 0.70 / 1.40 / 0.90 and white noise at each sector's scatter, fitted from perturbed parameters with ntri 1500:

| | incl | dt0 (d) | r_sum | k | T₂/T₁ | Depth scale S10 / S11 / S37 | χ²_red |
|---|---:|---:|---:|---:|---:|---|---:|
| Injected | 89.50 | 0.0026 | 0.134 | 0.320 | 0.590 | 0.70 / 1.40 / 0.90 | — |
| Start | 89.00 | 0.0020 | 0.128 | 0.360 | 0.550 | — | 6.25 |
| **Recovered** | 89.57 | 0.0025 | 0.135 | 0.328 | 0.592 | **0.707 / 1.389 / 0.904** | 1.21 |

- **Verified:** the fitter recovers the geometry and the per-sector dilution. A shared dilution on the same data gives χ²_red 14.1.
- **Verified:** mesh resolution matters at white-noise precision. χ²_red at the true parameters is 3.10 with ntri 400 (the pipeline's optimisation mesh) and 1.22 with ntri 1500. Per-sector fits should use `--ntri 1500` (~13 s per evaluation for 589 points, ~2 h for 600 evaluations).

**J1122, real data** (Teff 7,705 K, 578 dof):

| Start | ntri | χ² per-sector (χ²_red) | χ² shared dilution, same model | Depth scale S10 / S11 / S37 | incl | r_sum | k | T₂/T₁ |
|---|---:|---:|---:|---|---:|---:|---:|---:|
| `_7sector` result | 400 | 760.8 (1.32) | 833.9 | 0.77 / 1.22 / 1.01 | 89.8 | 0.186 | 0.512 | 0.632 |
| previous row | 1500 | 765.9 (1.33) | 846.9 | 0.77 / 1.18 / 1.05 | 90.4 (≡ 89.6) | 0.174 | 0.389 | 0.633 |
| `_7sector` result | 1500 | 769.5 (1.33) | 844.2 | 0.78 / 1.17 / 1.05 | 84.7 | 0.192 | 0.256 | 0.622 |

- **Verified:** the sectors need different dilutions. Sector 10's eclipse is about 0.77× the mean depth and sector 11's about 1.18×, the same in all three fits. Per-sector dilution lowers χ² by 75–81 for 4 extra parameters.
- **Not constrained:** the geometry. Two fits with χ² within 4 have k = 0.26 and 0.39 and incl 84.7° and 89.6°. With the dilution free per sector, the eclipse depth no longer pins the radii, so these data alone can't separate the solutions. That needs the 4 other sectors (64, 90, 99, 100, not in the repo) or a constraint on the total dilution (TIC contamination ratio 0.58).
- **Caveat:** sectors 10 and 11 are 30-min data, and the model does not integrate over the exposure (not yet implemented).

### Cloud run 2026-10-20 (daily routine)

Run started at 07:53 UTC after Kyle reset the usage (the 07:51 fire was skipped while paused). Archive hosts still blocked.

**White-noise χ² for every stored fit.** `photometry_check()` now also reports `white_noise`, `chi2_red_white` and `chi2_red_white_eclipse`. These are informational, not pass criteria. The white noise is estimated from second differences of the phase-sorted residuals, and the eclipse window is ±0.02 in phase. `src/checks/white_chi2_table.py` recomputes them from the 67 stored bundles; the pipeline χ²_red is reproduced exactly for all 67. Full table: `outputs/checks/white_chi2_table.csv`.

| Object (fit) | χ²_red (pipeline) | White noise | χ²_red (white) | χ²_red (white, eclipses) | Passes all |
|---|---:|---:|---:|---:|---|
| J1122 `_7sector` | 1.77 | 1.36 ppt | 1.9 | 6.2 | no |
| J0739 (round 1) | 2.90 | 2.13 ppt | 4.8 | 18.5 | no |
| J1604 `_gteffseedm10` (ref.) | 0.70 | 0.32 ppt | 25.4 | 116 | yes |
| J2209 (round 1) | 1.03 | 1.40 ppt | 30.7 | 18.3 | yes (RUWE 43, no parallax) |
| J2218 `_t9500` | 11.8 | 0.30 ppt | 25.2 | 20.0 | no |
| J2239 `_noirr2` | 11.5 | 0.50 ppt | 24.8 | 147 | no |
| J2235 (round 1) | 15.2 | 0.38 ppt | 33.6 | 39.4 | no |
| J0245 `_m10` | 3.80 | 3.03 ppt | 76.1 | 182 | no |
| J1732 (round 1) | 5.52 | 0.59 ppt | 83.7 | 434 | no |
| J2312 `_gteffnoirreccesm003` (ref.) | 0.39 | 0.16 ppt | 260 | 1,058 | yes |
| J1419 `_v4` (ref.) | 0.67 | 0.18 ppt | 331 | 1,915 | yes |

- **Verified:** no fit matches its light curve at the white-noise level. The bright, low-noise systems (J1419, J2312) have the largest misfit relative to their noise, J1604 is moderate, and J1122 and J0739 are closest.
- **Inferred:** this matches the 10-19 finding that the eclipse residuals are dominated by sector-to-sector depth differences, which the single-dilution model cannot absorb.

**J2312 with reflection on** (eccentric, l3 = 0, 215 dof):

| Tag | Start | Hi-res χ² | χ²_red | Bias prim / sec | All checks |
|---|---|---:|---:|---|---|
| `_gteffecc2seed` | from `_gteffnoirreccesm003` | 761.8 | 3.54 | −4.2 / +2.0σ | fail (prim. bias) |
| `_gteffecc2` | grid, 3 starts | 410.4 | 1.91 | −0.3 / −3.5σ | fail (sec. bias) |
| `_gteffnoirreccesm003` (ref., reflection off) | | 84.6 | 0.39 | −0.1 / +2.5σ | pass |

- **Verified:** reflection on fits worse by χ² ≥ 326. Reflection stays off for J2312. Its out-of-eclipse residual (1.5 ppt rms) is not explained by reflection.

**J0739 seeding test** (Teff −10%, then the nominal Teff seeded from the −10% start-1 optimum):

| Fit | Local-opt χ² | Hi-res χ² (169 dof) | χ²_red | Bias prim / sec | d ratio | Result |
|---|---:|---:|---:|---|---:|---|
| nominal (round 1) | 454.7 | 490.2 | 2.90 | — | — | fail |
| `_m10` (12,470 K) | 410.0 | 439.5 | 2.60 | −3.8 / +4.5σ | 1.16 | fail (bias) |
| `_seedm10` (13,856 K) | 455.7 | 478.0 | 2.83 | −4.6 / +5.1σ | 1.35 | fail (bias) |

- **Verified:** seeding finds no better optimum at the nominal Teff. J0739 still fails on its eclipse bias, and its W3 excess is ≤ 1.5σ.

### Cloud run 2026-10-19 (daily routine)

**J2312: χ² against fixed e sin ω.** New option `--bound esinw=LO,HI` (±0.002 here). Teff 9,932 K, reflection off, 215 dof, hi-res χ². Each value was run twice: once seeded from `_gteffnoirreccesm003`, and once from the optimum at a neighbouring e sin ω (`_fix2*`). The lower of the two is the profile:

| e sin ω | χ² (seed from best) | χ² (seed from neighbour) | Profile χ² | χ²_red | Bias prim / sec (better run) | All checks |
|---:|---:|---:|---:|---:|---|---|
| −0.02 | 195.9 | 198.1 | 195.9 | 0.91 | −0.6 / +4.5σ | fail (sec. bias) |
| 0.00 | 116.3 | 91.3 | 91.3 | 0.42 | −0.3 / +3.2σ | fail (sec. bias) |
| 0.01 | — | **83.9** | **83.9** | 0.39 | −0.2 / +2.4σ | pass |
| 0.02 | 98.8 | — | 98.8 | 0.46 | +0.2 / +1.4σ | pass |
| 0.035 | 92.5 | 88.5 | 88.5 | 0.41 | +1.3 / +2.6σ | pass |
| 0.05 | 89.8 | — | 89.8 | 0.42 | +0.4 / +2.1σ | pass |
| 0.065 | — | 101.4 | 101.4 | 0.47 | +1.0 / +1.8σ | pass |
| 0.08 | 131.6 | 116.0 | 116.0 | 0.54 | −1.0 / +1.2σ | pass |
| 0.10 | 162.9 | 140.8 | 140.8 | 0.66 | +2.4 / +2.0σ | pass |
| 0.13 | 201.6 | 202.4 | 201.6 | 0.94 | +2.5 / +1.2σ | pass |

- **Verified:** χ² has a broad minimum of 84–101 for e sin ω between 0.00 and 0.065. It rises to 116 at 0.08, 141 at 0.10, 202 at 0.13 and 196 at −0.02. e cos ω stays at −0.0023 to −0.0026 throughout.
- The two seeds disagree by up to 25 at the same e sin ω, so the minimiser leaves about ±10–25 of noise in each point (verified from the repeats).
- **Inferred:** 0 ≲ e sin ω ≲ 0.07 (e ≲ 0.07), with e sin ω ≈ 0.01 preferred. This uses the pipeline's flux errors, which are systematics-dominated (see below), so Δχ² is not a formal confidence level.
- The best fit (`_fix2esw0d010`, χ² 83.9) matches `_gteffnoirreccesm003` (84.6, free e sin ω 0.010), which stays the reference.

**Flux-error scale** (`src/checks/flux_error_scale.py`, output `outputs/checks/flux_error_scale.json`). It uses the stored best-fit models and `_binned.txt`:

| Fit | χ²_red (pipeline errors) | Median error in / out of eclipse | Bin-to-bin white noise | Residual rms in / out | χ²_red if errors = white noise (in / out) |
|---|---:|---|---:|---|---|
| J1419 `_v4` | 0.64 | 2.81 / 0.91 ppt | 0.13 ppt | 7.26 / 0.86 ppt | 2,983 / 42 |
| J1604 `_gteffseedm10` | 0.67 | 2.64 / 0.56 ppt | 0.24 ppt | 3.23 / 0.45 ppt | 182 / 3.6 |
| J2312 `_gteffnoirreccesm003` | 0.38 | 7.36 / 0.30 ppt | 0.12 ppt | 4.66 / 1.53 ppt | 1,583 / 171 |
| J2312 `_gteffnoirr` (circular) | 1.65 | 7.36 / 0.30 ppt | 0.12 ppt | 8.79 / 2.05 ppt | 5,634 / 307 |
| J0245 (round 1) | 3.71 | 14.8 / 11.3 ppt | 2.22 ppt | 35.1 / 22.8 ppt | 250 / 106 |
| J0739 (round 1) | 2.79 | 4.18 / 1.81 ppt | 1.85 ppt | 7.06 / 3.36 ppt | 15 / 3.3 |

- **Verified (from the code):** `sector_consensus_bin()` in `fetch_tess_lc.py` sets each bin's error from the scatter of the per-sector medians. Half the bins sit at the floor (the median error).
- Inside eclipses that scatter is 3–25× larger than outside. Sectors disagree on the eclipse depth there, probably from different dilution in QLP, SPOC and TESS-SPOC apertures (inferred; the raw per-sector data are not in the repo).
- **Consequence:** χ²_red < 1 does not mean the eclipses are fitted to the photon noise. Against the white noise of the binned curve, the in-eclipse residuals of all three passing fits are 13–55× too large. The χ²_red < 5 and bias < 3σ tests therefore measure agreement within the sector-to-sector depth spread, not a precise fit. Depths and radii carry that spread as a systematic.
- **Next (needs the raw light curves):** fit per-sector dilution (third light per sector or per pipeline), or bin each sector separately and fit them jointly. This would also bring the errors down to the white-noise level.

### Cloud run 2026-10-18 (daily routine)

**Running-median clip fixed** (`src/pipeline/fetch_tess_lc.py`, new `clip_mask()`). A > 6σ deviation from the 9-point running median is now dropped only if it is isolated, meaning neither neighbour deviates the same way by > 3σ. Re-running `src/checks/median_clip_sim.py --new` gives:

| Case (2 ppt noise) | Old clip: eclipse-core points removed | New clip |
|---|---:|---:|
| J1604, 30-min cadence | 95% / 100% (prim / sec) | 0% / 0% |
| J1604, 10-min cadence | 30% / 26% | 0% / 0% |
| J2312, 30-min cadence | 19% / 20% | 4.8% / 0% |
| Injected isolated bad cadences (40, −50 ppt) | 40 removed | 39 removed |

- The light curves themselves were **not** regenerated, because MAST is blocked. Existing `_binned.txt` files are unchanged.

**J2312 eccentric fits.** All have reflection off, 215 dof, and seeds from earlier optima (`--start-from`):

| Tag | Teff | Seed e sin ω | Hi-res χ² | χ²_red | Bias prim / sec | e cos ω | e sin ω (fit) | i | d ratio | All checks |
|---|---:|---:|---:|---:|---|---:|---:|---:|---:|---|
| `_gteffnoirrecc` (10-17, grid) | 9,932 | grid | 139.3 | 0.65 | −0.1 / +0.4σ | −0.0024 | 0.100 | 83.8° | 0.93 | pass |
| `_gteffnoirreccm10seed` | 8,939 | 0.100 | 139.8 | 0.65 | +0.8 / +1.6σ | −0.0023 | 0.102 | 83.7° | 0.81 | pass |
| `_gteffnoirreccp10seed` | 10,925 | 0.100 | 129.2 | 0.60 | +0.2 / +1.3σ | −0.0024 | 0.095 | 83.9° | 1.06 | pass |
| `_gteffnoirreccesw0` | 9,932 | 0.0 | 98.4 | 0.46 | −0.7 / +2.2σ | −0.0026 | 0.029 | 83.5° | 0.97 | pass |
| `_gteffnoirreccesm003` | 9,932 | −0.03 | **84.6** | **0.39** | −0.1 / +2.5σ | −0.0024 | 0.010 | 82.8° | 0.99 | pass |
| `_gteffnoirrecces006` | 9,932 | +0.06 | 90.5 | 0.42 | −0.0 / +2.7σ | −0.0024 | 0.052 | 83.4° | 0.96 | pass |
| `_gteffnoirreccesw0m10seed` | 8,939 | 0.033 | 80.3 | 0.37 | −0.2 / +1.7σ | −0.0024 | 0.043 | 83.2° | 0.85 | pass |
| `_gteffnoirreccesw0p10seed` | 10,925 | 0.033 | 81.5 | 0.38 | −0.5 / +2.3σ | −0.0024 | 0.040 | 83.3° | 1.11 | pass |

- **Verified:** e cos ω = −0.0023 to −0.0026 in every fit, matching the eclipse timing. Every fit passes every check. W4 excess is 12.4–12.8σ and W3 is 5.7–8.0σ.
- **Not constrained:** e sin ω ends between 0.010 and 0.102, depending on the seed. χ² changes by 55 across that range, but the minimiser stops near each seed, so the surface is not mapped. The low e sin ω fits (0.01–0.05) have lower χ² than the e ≈ 0.10 one. **Treat e as ≲ 0.1 with e sin ω unmeasured.**
- The new reference is `_gteffnoirreccesm003` (χ²_red 0.39, e ≈ 0.010). All the eccentric fits have χ²_red well below 1, so the binned flux errors are probably overestimated (inferred). That would also mean χ² differences understate the real significance.
- J1732 `_m10` (stopped again at the window limit): start 1 1,348, start 2 1,529, start 3 partial 1,267. All are above the nominal 1,002.3 and the fit still fails.

### Cloud run 2026-10-17 (daily routine)

**J2312 small-eccentricity refit** (`--teff 9932 --no-irrad --eccentric yes --tag _gteffnoirrecc`, 215 dof, 1.7 h):

| Fit | Local-opt χ² | Hi-res χ² | χ²_red | Bias prim / sec | d ratio | W3 / W4 | All checks |
|---|---:|---:|---:|---|---:|---|---|
| `_gteffnoirr` (circular, old reference) | 546.1 | 367.3 | 1.69 | −2.1 / +1.9σ | 1.02 | 7.0 / 12.6σ | pass |
| `_gteffnoirrecc` (eccentric) | 269.6 | **139.3** | **0.65** | −0.1 / +0.4σ | 0.93 | 7.0 / 12.6σ | **pass** |

- **Verified:** adding e cos ω and e sin ω lowers χ² by 228 for 2 extra parameters, at both resolutions. Fitted e cos ω = −0.0024, which agrees with the 16-min-early secondary (e cos ω ≈ −0.003) found in the two-week summary thread. i = 83.8°, k = 0.62, teffratio 1.01, l3 = 0 (not fitted).
- **Assumed / weakly constrained:** e sin ω = 0.100 (e ≈ 0.10, ω ≈ 91°) is set only by the ratio of the eclipse durations, so treat it as a model value, not a measurement. The earlier eccentric run with reflection on and l3 fitted (`_gteffecc`, 10-04) ended in a worse minimum (χ²_red 2.00, secondary bias −9.2σ).
- `_gteffnoirrecc` is J2312's new reference fit. The SED check is unchanged.

**Seeding test on the light-curve failures** (Teff −10% first, then seed the nominal Teff from it):

| Object | Fit | Local-opt χ² | Hi-res χ²_red | Bias prim / sec | d ratio | Result |
|---|---|---:|---:|---|---:|---|
| J0245 | nominal (round 1) | 623.6 | 3.84 | −2.0 / +3.8σ | — | fail |
| J0245 | `_m10` (7,798 K) | 616.3 | 3.80 | −1.9 / +3.5σ | 0.71 | fail (sec. bias, d ratio) |
| J0245 | `_seedm10` (nominal, seeded) | 623.6 | 3.84 | −2.0 / +3.8σ | 0.81 | fail; same optimum as before |
| J0332 | `_gteff` (18,920 K) | 18,891 | 125 | — | — | fail |
| J0332 | `_gteffm10` (17,028 K) | 16,597 | 77.5 | +9.4σ prim. | 1.49 | fail |
| J0332 | `_gteffseedm10` (18,920 K, seeded) | 16,501 | 96.1 | +33σ prim. | 1.50 | fail |
| J1732 | `_m10` (8,820 K) | start 1: 1,348; start 2 partial 1,848 | — | — | — | stopped at the window limit (nominal 1,002.3) |

- **Verified:** seeding finds no hidden minimum that rescues J0245 or J0332. J0245 returns to the same optimum. J0332 improves from χ² 18,891 to 16,501 but stays at χ²_red ~100. Both remain failures.
- J1732 `_m10` was stopped at 11:50 UTC in the second local-opt start. Its cache (`_localopt_starts_m10.json`) holds start 1 and the start-2 partial best, so a relaunch resumes.

**Running-median clip check** (`src/checks/median_clip_sim.py`, output `outputs/checks/median_clip_sim.json`):

- **From git:** the clip in `fetch_tess_lc.normalise()` has been there since the first commit (19e6290, 10-02). Every candidate `_binned.txt`, J2312 included, was added in that same commit. Git can't show which local script version built them, so it is **assumed, not proven**, that all were built with the clip.
- **Simulated:** each candidate's own binned eclipse profile was injected at TESS cadences with white noise of 2, 5 and 10 ppt, then the same clip was applied. At 200 s and 120 s cadence the clip removes essentially no eclipse points for J1604, J1419 or J2312. At 30-min cadence it removes 92–100% of J1604's eclipse-core points (its eclipses last 6 h, and the 9-point window spans 4.5 h). The 10-min cadence removes up to 30% (at 2 ppt noise). At 30 min it removes up to 20% of J2312's core points (at 2 ppt noise). J1419's long eclipses are barely touched.
- **Verified in the binned data:** J1604's eclipse-core bins still draw on all 5 sectors (N ≈ 240 per bin, same as out of eclipse). So no sector's eclipse core was lost completely, and the J1604 fit rests mostly on its 200 s sectors. J2312's 4 deepest primary bins draw on 2 sectors instead of 3 (N 49 vs a median of 62). That fits the clip removing its 30-min QLP cores, but data gaps can't be ruled out without the raw points (`_raw.txt` is not in the repo).
- **Not verified:** the raw light curves are needed to measure the actual loss. Until the clip is fixed (for example, exempting points inside the known eclipse windows), do not regenerate light curves.

### Cloud run 2026-10-16 (daily routine)

J1604 at ±10% Teff, reseeded from the new reference `_gteffseedm10` (hi-res, 195 dof):

| Teff | Tag | χ² | χ²_red | Bias prim / sec | JHKW1 χ² | d ratio | W3 / W4 | All checks |
|---|---|---:|---:|---|---:|---:|---|---|
| 12,726 K (−10%) | `_gteffm10seed` | 137.3 | 0.70 | +1.6 / −0.4σ | 0.18 | 0.83 | 2.4 / 8.9σ | **pass** |
| 14,140 K (Gaia) | `_gteffseedm10` | 136.2 | 0.70 | +2.8 / +0.2σ | 0.79 | 0.96 | 3.3 / 9.0σ | **pass** |
| 15,554 K (+10%) | `_gteffp10seed` | 128.1 | 0.66 | +1.6 / +0.3σ | 2.56 | 1.10 | 4.0 / 9.0σ | **pass** |

- **Verified:** J1604 now passes every check at −10%, Gaia and +10% Teff. The −10% failure from 10-12 (primary bias +3.6σ) came from a worse local minimum, not from the temperature.
- All three fits share one geometry: i 86.1°, r₁/r₂ ≈ 0.221/0.161, teffratio ≈ 0.975.
- J1604 is now as robust to ±10% Teff as J1419 and J2312.

### Cloud run 2026-10-15 (daily routine)

J1604 at the Gaia Teff, finished (hi-res, 195 dof):

| Tag | Local-opt χ² | Hi-res χ² | χ²_red | Bias prim / sec | JHKW1 χ² | d ratio | W3 / W4 | All checks |
|---|---:|---:|---:|---|---:|---:|---|---|
| `_gteff` (10-05) | 409.3 | 324.1 | 1.66 | +1.7 / −1.1σ | 0.7 | 0.96 | 3.2 / 9.0σ | pass |
| `_gteffms` | 336.4 | 274.9 | 1.41 | +1.5 / −1.2σ | 0.7 | 0.96 | 3.2 / 9.0σ | pass |
| `_gteffseedp10` | 248.8 | 197.2 | 1.01 | +0.8 / −0.1σ | 0.8 | 0.96 | 3.3 / 9.0σ | pass |
| **`_gteffseedm10`** | 180.1 | **136.2** | **0.70** | +2.8 / +0.2σ | 0.8 | 0.96 | 3.3 / 9.0σ | **pass** |

- **Verified:** J1604's best Gaia-Teff solution is `_gteffseedm10`: χ²_red 0.70, i = 86.13°, k = 0.731, q = 0.50, passing every check. It replaces `_gteff` as the reference fit.
- The SED result does not depend on which light-curve minimum is used: d ratio 0.96 and W4 9.0σ in all four.
- Its primary-eclipse bias (+2.8σ) is the closest to the 3σ limit. The +10%-seeded fit (χ²_red 1.01, bias +0.8σ) is a cleaner but worse-χ² alternative.
- **J2312, same seeding test:** seeded from its ±10% optima, J2312 at the Gaia Teff gives χ²_red 1.68 / 1.80 against 1.69 for `_gteffnoirr`. There is no deeper minimum, so its fit is already at its best, and it still passes all checks (d ratio 1.00, W3 6.9σ, W4 12.6σ).

- J1604 ±10% Teff reseeded from the new reference (`_gteffm10seed` / `_gteffp10seed`) was stopped in local optimisation at the 12:12 UTC cutoff. Partial bests: χ² 184.8 at −10% (vs 190.65 before) and **174.4 at +10%** (vs 280.1 before), both cached. The +10% fit was also stuck in a shallower minimum.

### Cloud run 2026-10-14 (daily routine)

J1604 at the Gaia Teff (14,140 K), local optimisation only (emcee was running at the cutoff, so no hi-res, bias or SED numbers yet):

| Tag | Start | Local-opt χ² |
|---|---|---:|
| `_gteff` (2026-10-05) | single start from the grid | 409.3 |
| `_gteffms` | best of 3 grid starts (413.4 / 336.4 / 454.3) | 336.4 |
| `_gteffseedm10` | seeded from the −10% Teff optimum (`--start-from`) | **180.1** |
| `_gteffseedp10` | seeded from the +10% Teff optimum | 248.8 |

- **Verified:** at the Gaia Teff, J1604 has a much deeper minimum than any grid start found: χ² 180.1 against 336.4. It is the same geometry as the ±10% fits: i 86.13°, k 0.731, teffratio 0.972, q 0.50. The 3 grid starts all landed in the i ≈ 85° family.
- The two seeded runs ended at different χ² (180.1 vs 248.8) from nearby vectors. The surface is rugged, so Nelder–Mead does not fully converge from every point; the lower value is the better estimate.
- **Code:** `run_phoebe_candidate.py --start-from <json>` skips the grid and starts the local optimisation from another fit's vector (params must match).

### Cloud run 2026-10-13 (daily routine)

- J1604 `_gteffms` (Gaia Teff 14,140 K, multi-start). Start 2 resumed from its partial best (522.1) and converged at **χ² 336.4** (i 85.06°, k 0.81, q 0.71). That beats the single-start `_gteff` (409.3) and start 1 (413.4).
- Start 2 is in the i ≈ 85° family, not the i ≈ 86.1°, k ≈ 0.73 minimum the ±10% fits found (χ² 190.7 / 280.1).
- Start 3 partial best: 696.1 after 300 evals (cached), stopped at the cutoff.
- Inferred: whether the Gaia-Teff fit also reaches the i ≈ 86° minimum depends on start 3.

### Cloud run 2026-10-12 (daily routine)

J1604 robustness fits finished (hi-res, 195 dof, same binned light curve):

| Setup | χ²_red | Primary / secondary bias | JHKW1 χ² | d_phot/d_Gaia | W3 / W4 excess | All checks |
|---|---:|---|---:|---:|---|---|
| Gaia Teff 14,140 K (`_gteff`, single local opt) | 1.66 | (pass) | | 0.96 | 3.2σ / 9.0σ | pass |
| −10% Teff 12,726 K (`_gteffm10`) | 0.75 | **+3.64σ** / −0.00σ | 0.18 | 0.83 | 2.4σ / 8.9σ | fails eclipse bias |
| +10% Teff 15,554 K (`_gteffp10`) | 1.01 | +2.03σ / +0.97σ | 2.55 | 1.10 | 4.0σ / 9.0σ | **pass** |

- Both ±10% fits land in the same new minimum (i ≈ 86.1°, r₁/r₂ ≈ 0.220/0.161, teffratio ≈ 0.972), which fits better than the Gaia-Teff solution (χ²_red 0.75–1.01 vs 1.66).
- At −10% the primary eclipse model is 3.6σ too deep on average, just over the 3σ limit, while χ²_red is 0.75. That is a marginal failure on one criterion.
- The SED result (W4 excess ≈ 9σ, d ratio 0.83–1.10) holds across ±10% Teff. Verified from the finished fits.
- J1604 `_gteffms` (Gaia Teff, multi-start): grid done (best 5023.7), start 1 → χ² 413.4 (cached), start 2 partial best 522.1 after 100 evals (cached), stopped at the cutoff.
- J2239 `_noirr3` (reflection off, eccentric, l3 fitted, k ≤ 2.5): χ²_red 12.7, primary bias −6.8σ, secondary +2.9σ, l3 = 0.002, d ratio 0.51, W4 5.2σ. It fails the light-curve and distance checks, and is no better than `_noirr2` (χ²_red 11.5). Third light does not rescue J2239.

### Cloud run 2026-10-11 (daily routine)

- **J1604 `_gteffm10` / `_gteffp10`: Nelder–Mead finished. Start 3 converged at χ² 190.65 (−10% Teff) and 280.11 (+10% Teff)**, against 409.3 for the Gaia-Teff fit at the same stage (`_gteff`, a single local optimisation). Both are cached in `_localopt<tag>.json`. emcee (about 2 h) was running at the cutoff and was stopped, so there is no hi-res χ²_red, eclipse bias or SED result yet.
- Rough scale (inferred): `_gteff` went from 409.3 (local opt) to 324.1 (hi-res, χ²_red 1.66, so about 195 dof). On that dof, the new local optima correspond to χ²_red ≈ 0.98 and ≈ 1.44 before hi-res.
- The start-3 solutions are a different minimum from start 1 or 2: i ≈ 86.1° (vs 85.0°), k ≈ 0.73 (vs 0.81–0.96), esinw ≈ 0.001 (vs 0.006–0.011). q is 0.50 at −10% and 0.65 at +10%, both inside the bounds (0.15–1.5).
- Verified: the Nelder–Mead runs are deterministic. Start 3 retraced the 10-10 trajectory exactly (χ² 198.15 at eval 525 both days).
- **Code:** an unfinished start now saves its best vector so far every 25 evaluations (`partial` in `_localopt_starts<tag>.json`), and the next run resumes from it instead of from the grid point.

### Cloud run 2026-10-10 (daily routine)

- J1604 `_gteffm10` / `_gteffp10`: start 2 finished and is cached (χ² 392.4 / 391.5). **Start 3 was much lower when stopped at the 12:15 UTC cutoff: χ² 198.1 (−10% Teff) and 281.4 (+10% Teff)**, against 409.3 for the converged Gaia-Teff fit (`_gteff`). Start 3 had not converged and its partial progress is not cached (only finished starts are), so the next run repeats it.
- Inferred, not verified: start 3 has found a different, better minimum. If it holds, the Gaia-Teff fit (`_gteff`, a single local optimisation from before multi-start) is probably also in a worse minimum, and J1604's χ²_red of 1.66 is an upper bound.

### Cloud run 2026-10-09 (daily routine)

- **J1419−56 with third light fitted (`_v4`, finished): passes all checks.** χ²_red 0.67 (χ² 151.2, 227 dof), eclipse bias −0.4/+2.5σ, JHKW1 χ² 0.09, d ratio 0.91, W4 excess 8.5σ. The fitted third light is 0.0001 (consistent with zero); i = 89.50°, r₁/r₂ = 0.0938/0.0468, k = 0.50 (at its lower bound), e = 0.138. This is a nearby minimum to `_v2` (χ² 144.7, secondary bias +3.1σ): χ² is 6.5 higher but the secondary bias drops below 3σ, so J1419's light-curve pass depends on which of two near-equal solutions is taken. Treat its secondary-eclipse fit as marginal rather than failed.
- J1604 `_gteffm10` / `_gteffp10` (`--powell-maxiter 6`): start 1 finished and is now cached (χ² 457.0 / 435.4); start 2 was at 405.8 / 392.0 when stopped (Gaia-Teff fit: 409.3).
- J2218 `_t9500ecc`: start 1 → χ² 3265.8 (cached), worse than circular (1936.3). Eccentricity does not help J2218.

### Cloud run 2026-10-08 (daily routine)

- **J2235+50 `_v2` (cached local optimum, finished):** χ²_red 15.4 (round 1: 15.2), eclipse bias −7.9/−8.2σ. It still fails the light-curve checks. Its SED check passes (JHKW1 χ² 4.3, d ratio 0.94, W4 excess 8.3σ), so the problem is the light-curve model, not the excess.
- J1604 `_gteffm10` / `_gteffp10` with `--powell-maxiter 6` were stopped again in the second Nelder–Mead start (best χ² 392.4 and 391.5, vs 409.3 converged at the Gaia Teff). Each start takes ~2 h on this container, and before today only finished stages were cached, so every day repeated start 1.
- **Fix:** `run_phoebe_candidate.py` now caches each finished Nelder–Mead start in `<name>_localopt_starts<tag>.json` and resumes at the next start.

### Cloud run 2026-10-07 (daily routine)

All four fits were stopped in the Nelder–Mead stage at the 11:56 UTC cutoff; none reached emcee, so there are no new result JSONs. Best χ² so far (same binned light curve as the comparison fit):

| Target (tag) | Change | Best χ² so far | Comparison |
|---|---|---:|---|
| J160415.99-562627.3 (`_gteffm10`) | Teff 12,726 K (Gaia −10%) | 392.4 | 409.3 at Gaia Teff (`_gteff`, converged) |
| J160415.99-562627.3 (`_gteffp10`) | Teff 15,554 K (Gaia +10%) | 417.7 | 409.3 |
| J141909.42-565518.1 (`_v4`) | third light fitted | 173.1 | 167.8 without l3 (`_v2`) |
| J221843.61+544715.0 (`_t9500ecc`) | 9,500 K, q fitted, eccentric | 3265.8 | 1936.3 circular (`_t9500`) |

- J1604 at −10% Teff already fits as well as at the Gaia Teff, so its light-curve pass does not hinge on the exact Teff; the full checks need a finished run.
- Third light does not improve J1419 so far, and eccentricity has not helped J2218 yet. Both are unfinished, so these are not final.

### Reliability of the Gaia and VSX EB labels (2026-10-06)

**How they find EBs.**
- Gaia DR3 `ECL` comes from the supervised machine-learning variability classifier (Rimoldini+2023), run on sparse G/BP/RP time series (tens of epochs over ~34 months). Every `ECL` source then goes to the EB pipeline (`vari_eclipsing_binary`, Mowlavi+2023), which fits a two-Gaussian (+ ellipsoidal) model. The labels are trained on literature classes and are probabilistic; red giants / long-period variables and ellipsoidal variables are known contaminants (background knowledge, not measured here).
- VSX is the AAVSO compilation. Each type is whatever the discovering survey or author assigned, after moderation. It ingests Gaia DR3, ZTF, ASAS-SN, ATLAS, WISE, OGLE and others, so a VSX entry is usually not independent evidence. Types ending in `:` are uncertain, and the generic type `E` is mostly from Gaia.

**What our 800 matches show** (`outputs/crossmatch/dd1_eb_matches_long.csv`, `dd1_gaia_veb.csv`, `dd1_candidates_scored.csv`):

| Check | Result |
|---|---|
| VSX entries that are Gaia DR3 re-ingests | 274 of 567 (48%); then ZTF 70, ASAS 38, OGLE 37 |
| VSX types flagged uncertain (`:`) | 83 of 567 |
| Gaia `ECL` matches whose SIMBAD type is a long-period variable / Mira | **97 of 407 (24%)**: median BP−RP 4.8, median Gaia "EB period" 0.76 d. These are red giants misclassified as EBs; their periods are spurious. |
| Gaia `ECL` matches confirmed by a non-Gaia, non-VSX survey | 73 of 407 |
| Gaia period agrees with a non-Gaia-derived period | 90 of 102 (88%) |
| Matches whose only evidence is Gaia (direct or via VSX) | 303 (262 tier C, 41 tier B; 81 of them LPV-like) |
| Matches whose only evidence is a VSX literature entry | 104 (90 tier C, 14 tier B; SIMBAD types include 21 LPV, 7 Wolf–Rayet, 5 symbiotic) |

**By tier.**
- **Tier A (12):** every object has ≥ 2 independent sources, none are LPV-like, and all 12 show eclipses in their TESS light curves (fitted with PHOEBE). Reliable.
- **Tier B (119):** no LPV-like objects, but 98 have only one independent source (41 Gaia-only, 14 VSX-literature-only). Treat these as EB candidates until TESS shows the eclipses.
- **Tier C:** all 97 LPV-like Gaia `ECL` objects are here, already removed by the `not_evolved_or_wind` cut.

**Conclusion.** Gaia `ECL` alone is not reliable for red sources (BP−RP ≳ 2.5 with sub-day periods), and VSX should never count as a separate confirmation of a Gaia label. With ≥ 2 independent surveys plus TESS eclipses (tier A), the EB nature is secure. For tier B, the next step is to check TESS light curves for eclipses at the catalogue period, which needs MAST.

### DD1.0 volunteer labels (2026-10-06)

Source: `data/catalogs/DD_1.0ObjectsFromMAST.csv`, the DD1.0 MAST table Alissa Bans shared on 2025-08-14 (30,659 subjects; she notes it is not the complete DD1.0 list). `src/crossmatch/join_dd1_labels.py` → `outputs/crossmatch/dd1_labels_join.csv`.

- 115 of 800 cross-matches are in the table: 22 tier B, 93 tier C, none of the 12 tier A.
- DD1.0 excess cut ([W1]−[W4] > 0.25, > 5σ, W4 S/N ≥ 10, M-dwarf > 0.9): all 115 pass.
- Volunteer majority "good" (goodFraction > 0.5): 22/22 tier B, 89/93 tier C.
- Science-team follow-up vetted YES: 10 tier B, 19 tier C; the rest are NotYetVetted.
- Not computable from this table: `w4rchi2`, `cc_flags`, `ext_flg`.
- With AllWISE photometry from the WZSubs tables, the DD1.0 [W1]−[W4] cut (> 0.25, > 5σ, W4 S/N ≥ 10, > 0.9 for M stars) passes for all 12 tier A, 116/119 tier B and 663/669 tier C. The tier-A objects still have no volunteer labels: the WZSubs tables carry photometry only.

### DD1.0 criteria and labels in the scored tables (2026-10-07)

`src/crossmatch/add_dd1_criteria.py` adds `dd_*` (DD1.0 cut) and `dd1_*` (volunteer labels) columns plus a `grade` to `outputs/crossmatch/dd1_candidates_scored.csv`; `make_tables.py` now shows "DD1 cut", "DD1 label" and "grade" in `tierA_table.md` / `tierB_top40_table.md`. The DD1.0 cut uses [W1]−[W4] > 0.25 and > 5σ, W4 S/N ≥ 10, W4 `cc_flags` = 0, `ext_flg` = 0, and > 0.9 for M stars. **`w4rchi2` is not applied**: it is in neither the WZSubs tables nor the AllWISE cache.

`grade` = tier, plus "+" when the DD1.0 science team marked the object YES, or "−" when the DD1.0 cut fails or the volunteer majority is not "good".

| Tier | DD1 cut passes | Agrees with our excess check | grade |
|---|---:|---:|---|
| A (12) | 12 | 12 | 12 A (no labels exist for tier A) |
| B (119) | 110 | 110 | 100 B, 10 B+, 9 B− |
| C (669) | 466 | 452 | 447 C, 15 C+, 207 C− |

All 9 tier-B disagreements are "ours only": our check accepts W4 `cc_flags` = `d` (diffraction spike), which DD1.0 rejects (6 objects), and 3 objects have W4 S/N 9.96 (σ_W4 = 0.109 mag), just below 10. In tier C, 75 pass only DD1.0's cut and 142 pass only ours.

### SED check with the AllWISE cache (2026-10-06)

`src/crossmatch/build_allwise_cache_from_wzsubs.py` builds `outputs/crossmatch/dd1_support_cache/allwise.csv` from the WZ_subjects tables (AllWISE W1–W4 + 2MASS JHK); it reproduces the J1419 round-1 check exactly (χ²_JHKW1 0.10, d ratio 0.91). `src/pipeline/recheck_sed.py` was then run on every result.

| Target (tag) | χ²_red | JHKW1 χ² | d_phot/d_Gaia | W3 excess σ | W4 excess σ | Passes all |
|---|---:|---:|---:|---:|---:|---|
| J141909.42-565518.1 (round 1) | 0.92 | 0.1 | 0.91 | −0.1 | 8.5 | **yes** |
| J141909.42-565518.1 (`_v2`) | 0.63 | 0.1 | 0.90 | 0.0 | 8.5 | no (sec. bias 3.1σ) |
| J141909.42-565518.1 (`_v4`, l3 fitted, 10-09) | 0.67 | 0.1 | 0.91 | −0.1 | 8.5 | **yes** (sec. bias 2.5σ) |
| J160415.99-562627.3 (`_gteff`) | 1.66 | 0.7 | 0.96 | 3.2 | 9.0 | **yes** |
| J160415.99-562627.3 (`_gteffseedm10`, 10-15, **new reference**) | 0.70 | 0.8 | 0.96 | 3.3 | 9.0 | **yes** (prim. bias 2.8σ) |
| J160415.99-562627.3 (`_gteffseedp10`, 10-15) | 1.01 | 0.8 | 0.96 | 3.3 | 9.0 | **yes** |
| J160415.99-562627.3 (`_gteffms`, 10-15) | 1.41 | 0.7 | 0.96 | 3.2 | 9.0 | **yes** |
| J160415.99-562627.3 (`_gteffm10`, 10-12) | 0.75 | 0.2 | 0.83 | 2.4 | 8.9 | no (prim. bias 3.6σ) |
| J160415.99-562627.3 (`_gteffp10`, 10-12) | 1.01 | 2.6 | 1.10 | 4.0 | 9.0 | **yes** |
| J160415.99-562627.3 (`_gteffm10seed`, −10% Teff, 10-16) | 0.70 | 0.2 | 0.83 | 2.4 | 8.9 | **yes** |
| J160415.99-562627.3 (`_gteffp10seed`, +10% Teff, 10-16) | 0.66 | 2.6 | 1.10 | 4.0 | 9.0 | **yes** |
| J231201.40+532028.6 (`_gteffnoirr`) | 1.69 | 1.6 | 1.02 | 7.0 | 12.6 | **yes** |
| J231201.40+532028.6 (`_gteffnoirrseedm10`, 10-15) | 1.68 | 1.7 | 1.00 | 6.9 | 12.6 | **yes** |
| J231201.40+532028.6 (`_gteffnoirrseedp10`, 10-15) | 1.80 | 1.6 | 1.01 | 6.9 | 12.6 | **yes** |
| J231201.40+532028.6 (`_gteffnoirrm10`) | 1.64 | 5.3 | 0.87 | 5.6 | 12.4 | **yes** |
| J231201.40+532028.6 (`_gteffnoirrp10`) | 1.78 | 1.7 | 1.16 | 7.9 | 12.8 | **yes** |
| J231201.40+532028.6 (`_gteffnoirrecc`, eccentric, 10-17) | 0.65 | 1.5 | 0.93 | 7.0 | 12.6 | **yes** |
| J231201.40+532028.6 (`_gteffnoirreccesm003`, eccentric, 10-18, **new reference**) | 0.39 | 1.6 | 0.99 | 7.0 | 12.6 | **yes** |
| J231201.40+532028.6 (`_gteffnoirreccesw0m10seed`, −10% Teff, 10-18) | 0.37 | 4.9 | 0.85 | 5.7 | 12.4 | **yes** |
| J231201.40+532028.6 (`_gteffnoirreccesw0p10seed`, +10% Teff, 10-18) | 0.38 | 1.8 | 1.11 | 8.0 | 12.8 | **yes** |

Other fits fail on the light curve (χ²_red or eclipse bias), not on the SED. J2209 (M dwarfs) has no Gaia distance ratio. J2239 now has d ratio 0.52–0.55, too luminous for the Gaia distance.


## Reproduce

```bash
python3 -m venv .venv-tess   # or use ~/phoebe-env/bin/python -m venv
.venv-tess/bin/pip install astroquery lightkurve pandas matplotlib scipy tabulate
unzip ~/Downloads/WZSubs.zip -d data/catalogs -x "__MACOSX/*"
.venv-tess/bin/python src/crossmatch/build_dd_catalogs.py
.venv-tess/bin/python src/crossmatch/crossmatch_eb_surveys.py          # ~20 min (CDS XMatch)
.venv-tess/bin/python src/crossmatch/sanity_checks.py                  # ~10 min
.venv-tess/bin/python src/crossmatch/make_tables.py
.venv-tess/bin/python src/pipeline/fetch_tess_lc.py --designation <J...> --ra <deg> --dec <deg> --tic <TIC> --period <d>
~/phoebe-env/bin/python src/pipeline/run_phoebe_candidate.py --designation <J...>
```

### Cloud run 2026-11-07 (daily routine)

No new fits or cross-matches (archives still blocked). The full tier A+B table now lives in `outputs/crossmatch/candidates_all_in_one.csv` (131 rows, 74 columns), with a spreadsheet version that adds the source catalogues and per-catalogue IDs in `outputs/crossmatch/DD1_EB_candidates.xlsx`. Catalogue counts across the 131: VSX 80, Gaia DR3 ECL 67, ASAS-SN 21, TESS OBA EBs 18, ATLAS 15, TESS EBs 9, WISE 8, ZTF 8, OGLE LMC 4, CRTS 3, ASAS-3 1, CRTS-South 1 (all within 3″).

### Cloud run 2026-11-08 (daily routine)

No change: archives still blocked, no new fits or cross-matches. Tables as of 11-07.

### Cloud run 2026-11-09 (daily routine)

No change: archives still blocked, no new fits or cross-matches. Tables as of 11-07.

### Tier A: binary photosphere, distance and dust location (2026-11-14)

`src/checks/tierA_geometry.py` → `outputs/crossmatch/tierA_geometry/tierA_geometry.csv`. It uses each object's adopted PHOEBE fit (no new fits). The two-star photosphere R₁²B(T₁)+R₂²B(T₂) is scaled to J, H, Ks and W1. The dust is placed at its grey-blackbody equilibrium radius r = ½·√(R₁²T₁⁴+R₂²T₂⁴)/T_d², which is a lower limit, since small grains run hotter. That radius is compared with the binary separation a.

| Object | LC χ²_red | a (AU) | binary-phot χ² JHKW1 | d_phot/d_Gaia | W3 / W4 σ above binary phot | T_dust (K) | r_dust (AU) | r_dust / a |
|---|---:|---:|---:|---:|---|---:|---:|---:|
| J0739−36 | 2.60 | 0.037 | 4.0 | 1.16 | 0.5 / 17.2 | 125 | 62 | 1676 |
| J2218+54 | 11.8 | 0.044 | 38.6 | 1.12 | 20.5 / 13.8 | 161 | 26 | 597 |
| J2312+53 | 7.15 | 0.116 | 1.7 | 0.99 | 6.9 / 12.6 | 200 | 29 | 252 |
| J0245+48 | 3.80 | 0.102 | 18.4 | 0.71 | −4.2 / 9.8 | 70 | 178 | 1751 |
| J2235+50 | 15.2 | 0.192 | 4.3 | 0.95 | −0.8 / 8.3 | 208 | 65 | 341 |
| J1604−56 | 0.70 | 0.071 | 0.8 | 0.96 | 3.3 / 9.0 | 140 | 97 | 1364 |
| J1419−56 | 0.67 | 0.225 | 0.1 | 0.91 | −0.0 / 8.5 | ≤40 (floor) | ≥868 | ≥3865 |
| J0459+16 | 22.4 | 0.042 | 20.4 | 0.95 | 6.1 / 8.9 | 134 | 60 | 1428 |
| J2209+58 | 1.03 | 0.022 | 7.2 | – (no parallax) | 6.3 / 7.2 | 234 | 0.9 | 41 |
| J0332+52 | 77.5 | 0.062 | 24.4 | 1.49 | 6.0 / 7.9 | 124 | 247 | 3971 |
| J1732−36 | 5.52 | 0.066 | 5.4 | 0.70 | −1.2 / 6.5 | ≤40 (floor) | ≥552 | ≥8358 |
| J2239+58 | 11.5 | 0.061 | 1.7 | **0.52** | −3.4 / 5.3 | ≤40 (floor) | ≥388 | ≥6314 |

- **Verified:** the W4 excess survives the two-star photosphere for all 12 (5.3–17.2σ). The binary-photosphere χ² is < 60 for all 12. The distance ratio is inside 0.6–1.8 for 10; J2239 is 0.52 (fails) and J2209 has no parallax.
- **Verified (arithmetic):** the dust sits 41–8000+ binary separations out, far beyond the ~2–4 a circumbinary stability limit (Holman & Wiegert 1999). So if the excess is a disk, it is circumbinary for every tier A system. This conclusion does not need better light-curve fits:
  - a scales only as M^⅓ with the assumed mass;
  - r_dust would need to be ~100× smaller to approach the stability limit.
- **Assumed:** one dust temperature from the single-blackbody excess fit; grey grains; R and T from fits that, for 8 of 12, fail the light-curve criteria (χ²_red ≥ 5 or eclipse bias), so their individual R and T are approximate.
- **J2209+58 caveat (inferred, 11-14):** its 3,350 K is our free blackbody fit only; TIC and Gaia give no Teff, and it lies at b = +1.9°. Gaia parallax −1.10 mas (S/N −2.0) is incompatible with a G = 13.4 M dwarf, which would be at ~50 pc with ϖ ~20 mas, and TIC labels it GIANT. So it is probably a distant, reddened system. Its PHOEBE radii, separation and r_dust above (built on M-dwarf masses) are then wrong. It passed `c_nearby` only because a missing distance passes by default (`sanity_checks.py:326`).

### Tier A: is the W4 source compact and centred? (2026-11-15)

`src/checks/tierA_w4_shape.py` → `outputs/crossmatch/tierA_w4_shape/tierA_w4_shape.csv`. AllWISE Atlas strips are read from the IRSA AWS mirror with HTTP range requests. A Gaussian + plane is fitted in W3 and W4 within 20″ (and in W4 within 30″). The same fits on isolated field W4 sources in the same tile set the reference, so no noise model is assumed. In tile 3476p530 the 40-star empirical PSF gives Gaussian FWHM 16.1″ (W4, 20″), 20.2″ (W4, 30″) and 13.3″ (W3, 20″), matching the field medians. The KL14 cut is Koenig & Leisawitz (2014): keep W4 only if w4rchi2 < 0.2·w4snr − 2. Catalogue values come from IRSA SCS on 11-15.

| Object | w4snr / w4rchi2 | KL14 cut | W4 offset from star | W3→W4 shift, field pctile | W3 FWHM | W4 FWHM (field 50% / 95%) | W4 width pctile |
|---|---|---|---:|---:|---:|---|---:|
| J0739−36 | 21.1 / 1.21 | pass | 0.4″ | 11 | 13.4″ | **20.6″** (16.2 / 17.0) | 100 |
| J2218+54 | 14.3 / 1.16 | fail (S/N) | 2.5″ | 74 | 13.7″ | 16.1″ (16.0 / 20.6) | 57 |
| J2312+53 | 17.5 / 1.14 | pass | 2.2″ | 92 | 14.2″ | **20.8″** (16.5 / 18.4) | 100 |
| J0245+48 | 16.6 / 1.17 | pass | 2.2″ | – (0 field) | 13.2″ | 18.1″ (PSF 16.1) | – |
| J2235+50 | 23.1 / 1.26 | pass | 0.9″ | 55 | 13.2″ | 18.1″ (16.1 / 19.8) | 82 |
| J1604−56 | 12.0 / 1.17 | fail (S/N) | **no compact W4 peak** (fit hits bounds) | – | – | – | – |
| J1419−56 | 13.0 / 0.97 | fail (S/N) | 0.7″ | 77 | 13.1″ | **20.7″** (16.0 / 16.7) | 100 |
| J0459+16 | 12.8 / 1.06 | fail (S/N) | 0.8″ | 67 | 13.6″ | **20.5″** (15.5 / 18.7) | 100 |
| J2209+58 | 11.6 / 0.90 | fail (S/N) | 1.6″ | 53 | 13.4″ | 16.4″ (16.5 / 20.9) | 41 |
| J0332+52 | 12.1 / 1.13 | fail (S/N) | 1.3″ | 78 | 13.3″ | **19.5″** (16.0 / 18.2) | 100 |
| J1732−36 | 10.7 / 1.17 | fail (S/N) | 2.2″ | 46 | 12.9″ | **23.5″** (16.0 / 19.0) | 97 |
| J2239+58 | 11.2 / 0.89 | fail (S/N) | 1.3″ | 67 | 12.5″ | 19.8″ (16.3 / 22.5) | 92 |

- **Verified:** the KL14 cut passes only 4 of 12, and every failure is on S/N (the cut needs about S/N 15 when w4rchi2 ≈ 1). All 12 have w4rchi2 0.89–1.26, so the AllWISE profile fits are not flagged as extended.
- **Verified:** where a W4 source is found, it is centred on the star within 0.4–2.5″, and the W3→W4 shift is inside the field-source spread for all 10 with a field reference (shift × SNR at the 11th–92nd percentile).
- **Verified:** J1604 has no compact W4 peak at the star. This agrees with the PC contamination check (`outputs/j1604_contamination/`), which found the W4 excess falls to 1.2–2.5× with a local background.
- **Verified:** at 12 µm all 11 measured targets are point-like (12.5–14.2″ against the 13.3″ PSF). At 22 µm, 7 are broader than ≥ 97% of field point sources: J0739, J2312, J1419, J0459, J0332, J1732 and J0245 (18.1″ against the 16.1″ PSF, no field reference). J2218 and J2209 are point-like. J2235 and J2239 are borderline (82nd and 92nd percentiles).
- **Independent check:** J2209 is point-like here, and Spitzer MIPS 24 µm (6″ beam) shows a compact source carrying 0.91 of the W4 flux (`outputs/spitzer_mips24/`). So the width test gives the right answer where sharper data exist.
- **Inferred:** a W4-only broadening of ≈ √(20.7² − 16.1²) ≈ 13″ means W4 light on 10⁴ AU scales (5,000 AU for J0739 at 396 pc; 10,000 AU for J2312). That is nebular or interstellar dust warmed by these hot (≥ 10,000 K) stars, not a debris disk. The stars' W4 excesses are therefore upper limits on any compact disk. J2209 and J2218 now have the cleanest W4 morphology in tier A, but both have unreliable stellar parameters (J2209: no parallax and unknown Teff; J2218: light-curve χ²_red 11.8 and a hand-set T₁).
- **Update (J2312 only):** with the method-B nebula model subtracted first, J2312's W4 width is 18.8″ rather than 20.8″, so about half of its broadening is the nebula ridge (`outputs/j2312_contamination/README.md`). The other six broadened stars have not had a nebula model subtracted yet, so their widths are upper limits on intrinsic broadening in the same sense.

### Tier A: nebula-modeled W4 flux and width (2026-11-15 daily run)

`src/checks/tierA_nebula_model.py` → `outputs/crossmatch/tierA_w4_shape/tierA_nebula_model.csv`. This is J2312's method B (12 µm image as a nebula template + PSF + plane, < 150″) applied to each tier A star, with the quadratic-background fit (< 55″) alongside. Empirical PSFs come from isolated field stars within ±1925″, with 5–40 stars per target. Fluxes are scaled to AllWISE w4mpro through the catalogue-like fit. The photosphere is the binary photosphere (`tierA_geometry.csv`). σ uses the catalogue W4 error only. The width is the Gaussian + plane FWHM within 20″ after the template nebula model is subtracted, against the same fit on the PSF. On J2312 this reproduces the 11-14 result: 11.6 mJy (2.69×) with a 21-star PSF, against 11.8 mJy with the 40-star PSF.

| Object | Nebula colour s (F22/F12) | Catalogue-like | Quadratic: × phot (σ) | 12 µm template: × phot (σ) | FWHM raw → nebula removed (PSF) |
|---|---:|---:|---|---|---|
| **J2218+54** | 0.80 | 31.0× | **30.2× (13.5)** | **28.7× (12.8)** | 16.1″ → **16.2″** (16.2″) |
| **J2209+58** | 0.83 | 2.63× | **3.10× (9.3)** | **2.47× (6.5)** | 16.4″ → **15.9″** (16.4″) |
| J2312+53 | 1.00 | 3.56× | 2.87× (9.2) | 2.69× (8.3) | 20.8″ → 18.8″ (16.2″) |
| J0739−36 | 0.65 | 5.23× | 4.15× (12.8) | 5.17× (17.0) | 20.6″ → 20.4″ (15.9″) |
| J1419−56 | 1.34 | 2.87× | 2.05× (4.8) | 2.73× (7.9) | 20.7″ → 23.6″ (16.2″) |
| J0459+16 | 1.41 | 3.33× | 2.21× (4.6) | 2.84× (7.0) | 20.5″ → 19.2″ (16.1″) |
| J0332+52 | 0.93 | 2.83× | 1.66× (2.8) | 2.87× (8.0) | 19.5″ → 19.1″ (16.3″) |
| J0245+48 | 1.15 | 2.42× | 1.47× (3.2) | 2.31× (9.0) | 18.1″ → 17.4″ (16.0″) |
| J1604−56 | 0.86 | 4.03× | 1.59× (1.7) | 3.25× (6.7) | 24.9″ → 20.7″ (16.1″) |
| J1732−36 | 1.01 | 2.52× | 1.87× (3.7) | 2.19× (5.1) | 23.5″ → no compact peak |
| J2235+50 | 1.37 | 1.56× | 1.05× (0.7) | 1.57× (8.5) | 18.1″ → 17.3″ (16.0″) |
| J2239+58 | 1.01 | 1.89× | 1.43× (2.6) | 1.34× (2.0) | 19.8″ → no compact peak |

- **Verified, and robust to the background model:** only J2218 and J2209 keep a ≥ 6σ excess under both nebula models and are point-like once the nebula is removed. J2209's point-like source agrees with its compact MIPS 24 µm detection.
- **Excess robust, but the source is extended:** J2312 (18.8″) and J0739 (20.4″) stay ≥ 8σ under both models but are broader than a point source after nebula removal. J0739's nebula is faint (s = 0.65, the lowest), so its ~13″ component is not the ridge-type nebula seen at J2312.
- **Model-dependent (quadratic < 5σ):** J1419, J0459, J0332, J0245, J1604, J1732, J2235, J2239. For these the excess depends on how the nebula is modeled. J1604 drops to 1.6× with a quadratic, which agrees with the PC contamination check. J1732 and J2239 have no compact W4 peak once the nebula is removed.
- **Assumed:** one nebula colour per field (template method); σ excludes the photosphere and model systematics. The stellar parameters of J2209 (no parallax, unknown Teff) and J2218 (χ²_red 11.8, hand-set T₁ = 9,500 K) are unreliable, so their × phot values could shift.

### J2218: FFI per-sector fit and eclipse timing (2026-11-16 daily run)

FFI light curve from the AWS cubes (`fetch_tess_ffi_s3.py`; sectors 16, 17, 56, 57, 76, 77, 83, 84; 64,056 points), fitted per sector with `fit_per_sector_dilution.py` (Roche, T₁ 9500 K fixed, q free, ntri 400; 1514 sector-bins).

| Fit | Change | χ² | χ²_red | incl | k | T₂/T₁ | q | depth scales |
|---|---|---:|---:|---:|---:|---:|---:|---|
| start (`_t9500`, QLP consensus fit) | — | 20947 | — | 76.8° | — | 0.706 | 0.32 | — |
| `_persectorffi` | 200 evals | 18853 | 12.64 | 77.0° | 0.341 | 0.706 | 0.344 | 0.983–1.014 |
| `_persectorffi_dt` | S16 +11.7, S17 +10.9 min | **14820** | **9.93** | 77.2° | 0.341 | 0.709 | 0.346 | 0.984–1.010 |

- **Verified:** the eight sectors agree on dilution (depth scales within 1.6% of 1), so contamination is not what limits the fit. Exposure smearing for the 30-min sectors changes χ² by +3.
- **Verified (timing scan, `persector_timing.py`):** S16 and S17 (2019) eclipses arrive +11.7 and +10.9 min late; S56–S84 (2022–2024) are within ±2.3 min. A linear ephemeris correction leaves χ² 908 for 8 sector shifts.
- ~~**Inferred:** an eclipse-timing variation, from a third body's light-travel time or apsidal motion. The 30-min FFI timestamps are not the cause, since J2312's S17 FFI shift is consistent with zero. If there is a third star, it adds light at 22 µm and lowers the W4 excess, so the O−C needs checking with the ASAS-SN/ATLAS epochs before J2218's 28.7× is quoted as a disk.~~ Superseded 2026-11-16 by the O−C check below. (The J2312 control was weak: its period was fitted to the same S16/S17/S57 data, which absorbs a common S16/S17 offset.)

#### J2218 O−C check (2026-11-16)

Scripts: `src/checks/eclipse_split_timing.py` (model-independent, empirical template from S56–S84, smeared to each sector's exposure) and `src/checks/j2218_oc_gaia_tess.py`. Outputs in `outputs/candidates/J221843.61+544715.0/timing/` and `..._split_timing.json`.

| Epoch | Data | O−C (min) |
|---|---|---:|
| 2015.9 (2014.8–2017.4) | Gaia DR3 G epoch photometry, 50 points | **+39.2 ± 1.9** |
| 2019.7 | TESS S16 / S17 | +9.1 ± 1.9 / +8.6 ± 1.7 |
| 2022.7 | TESS S56 / S57 | −1.8 ± 0.5 / −2.2 ± 0.5 |
| 2024.2 | TESS S76 / S77 | −0.3 ± 0.5 / +0.5 ± 0.6 |
| 2024.7 | TESS S83 / S84 | +2.1 ± 0.5 / +2.2 ± 0.5 |

- **Verified: not apsidal motion.** Primary and secondary shift together in every sector (primary − secondary = +0.9 ± 4.7 and +0.6 ± 4.5 min in S16/S17, within ±1 min elsewhere). Apsidal motion would move them in opposite directions (≈ ±18 min apart here). The orbit is also circular (e cos ω ≈ 0.0005; the eccentric fit was worse).
- **Verified: not a TESS/TESScut timestamp artifact.** Gaia, a different instrument, shows a larger offset (+39 min) in the same direction, and the TESS points alone trace curvature (2022 → 2024 rises 4 min).
- **Verified: the O−C is curved.** Linear ephemeris: χ² 403 for 9 points. Quadratic: χ² 7.7 (6 dof). Fitted to TESS alone, the quadratic predicts Gaia at +55 min against +39 observed (the linear model predicts −2). The quadratic gives **dP/dt ≈ +5.6 × 10⁻⁶ d/yr (+0.49 s/yr)**, with the O−C minimum near 2022.8.
- **Inferred, two readings that this baseline can't separate:** (1) a steady period increase, which is what Algol-type mass transfer onto the more massive star produces (conservative estimate Ṁ ~ 1 × 10⁻⁶ M☉/yr for M₁ 2.3, M₂ 0.8); (2) a third body's light-travel time with semi-amplitude ≳ 20 min (a₁₂ sin i ≳ 2.5 AU) and P₃ ≳ 15–20 yr, giving a minimum tertiary mass of roughly 0.5–0.9 M☉ for P₃ 40–20 yr. More epochs before 2014 (ASAS-SN, which is blocked from the cloud) or after 2025 would separate them.
- **Inferred: either way the W4 excess survives.** A stellar tertiary is a photosphere: it would raise W1/W2 along with W4, but W2 is 1.009× the model, so it can't produce a 28.7× excess at 22 µm. A ~0.5–0.9 M☉ tertiary next to a 2.3 M☉ + 0.8 M☉ pair also adds only a few percent of the optical light, so its effect on T₁ and the dilution is small.
- **Gaia DR3 cross-checks:** RUWE 0.96, no acceleration solution, SB1 orbit P 1.66937 ± 0.00008 d, K₁ 74.1 ± 4.3 km/s, e 0.07 ± 0.05 (consistent with circular). The mass function 0.070 M☉ suggests q ≈ 0.40 for M₁ 2.3 M☉ against the photometric q ≈ 0.34 (not followed up).
- ZTF i (32 points, mostly flagged) does not constrain the timing (−21 +23/−29 min).
- **ASAS-SN V (added 2026-11-17):** the public photometry database (`asas-sn.osu.edu/photometry/759bf07a-fbef-5e62-8687-fbd33330a2b8.csv`, saved as `timing/asassn_V_lc.csv`) holds 161 epochs from 2014-12 to 2018-07, with nothing earlier. Timed the same way as Gaia, 2014–2017 gives **+50.5 +5.3/−6.3 min at 2016.6** (χ²_red 2.7), against +33 min from the quadratic. That is ~2.7σ high but in the same direction as Gaia; 2018 (13 points) is unconstrained. Catalina CSDR2 does not cover this field. NSVS (1999–2000), where the quadratic predicts ≈ +8 h, is blocked from the cloud (skydot.lanl.gov).
- **Roche-lobe check (2026-11-17, verified arithmetic, Eggleton 1983):** `_persectorffi_dt` gives q 0.346, r₁ 0.338, r₂ 0.115 (fractions of a). The lobe radii are r_L1 0.473 and r_L2 0.292 (0.306 at Gaia's SB1-implied q ≈ 0.40). So the secondary is at ~40% of its lobe and the primary at ~71%. **The model is detached, which does not support mass transfer.** Caveat: the eclipses are partial (i 77°), so k may be degenerate; a forced semi-detached fit has not been tried. PHOEBE is not installed in this cloud session.
- **DASCH (Harvard plates, 1888–1990; added 2026-11-17).** I pulled DR7 from `api.starglass.cfa.harvard.edu/public/dasch/dr7` (APASS ref 422184361544715). 1,975 detections; 1,335 survive the quality cuts (rms 0.14 mag). Script `src/checks/j2218_dasch_timing.py`; data `timing/dasch_dr7_apass_422184361544715.csv`; plot `timing/J221843.61+544715.0_oc_century.png`.
  - **Verified:** a blind template search over 1.2–2.5 d (43k trial periods) puts its top peak at **P = 1.669254 d** (Δχ² 93.6; the 99.9th percentile of all trials is 21). The plates recover the binary's period on their own.
  - **Verified:** folded on the modern ephemeris (P 1.669258, T₀ from TESS), the century as a whole gives O−C +0 ± 12 min. By era: **1922: +17 (+2…+38) min; 1942: −58 (−87…−31) min; 1975: +12 (−10…+36) min.**
  - **Verified: this rules out a steady period increase.** Extrapolated, the 2015–2024 parabola (dP/dt +0.49 s/yr) predicts O−C of days by 1920–1975, which would smear the plate eclipses out entirely. Instead, the O−C has stayed within about ±1 hr of a constant period for 130 years. The 2015–2024 curvature is part of a bounded, cyclic variation.
  - **Inferred:** this favors a third body's light-travel time over mass transfer, which also fits the detached Roche-lobe result. The peak-to-peak O−C range, about 1.8 hr (1942 −58 against 2016 +50), suggests a₁₂ sin i ~ 6–7 AU and P₃ of decades. The Applegate (magnetic-cycle) mechanism can also make a bounded O−C and isn't excluded. The era points are too coarse to fit an orbit yet.
- **Spot check (2026-11-17, `src/checks/oconnell_per_sector.py`, `timing/..._oconnell_per_sector.json`).** Out-of-eclipse Max I − Max II per sector, in ppt: S16 +0.8 ± 0.4, S17 +1.7 ± 0.4, S56 +1.4 ± 0.2, S57 −1.0 ± 0.2, S76 +0.9 ± 0.1, S77 −0.3 ± 0.2, S83 +0.6 ± 0.2, S84 +3.8 ± 0.2. The ellipsoidal cos 2φ term is steady at −17.1 to −18.1 ppt.
  - **Verified (measurement):** the O'Connell asymmetry changes size and sign between adjacent sectors (S56 → S57, S83 → S84).
  - **Inferred:** this looks like evolving cool starspots, i.e. magnetic activity, most likely on the cooler secondary. If so, it is a 2–4% variation of that star's own light. An accretion hot spot would stay fixed in the binary frame. So this argues against mass transfer and gives Applegate the activity it needs, though not the energy (rough thin-shell estimate: 10–170× the secondary's luminosity).
  - **Caveat:** the FFI per-orbit polynomial detrending could leak into the sin φ term at the ~1 ppt level; a spot model in PHOEBE hasn't been tried.
- **Third-body orbit fit (2026-11-17, `src/checks/j2218_ltte_fit.py`, tentative).** DASCH was timed in 11 windows of about a decade, with bootstrap errors. Seven windows have Δχ² ≥ 9 against no eclipse: 1933 +37 ± 59, 1938 +1 ± 14, 1942 −85 ± 52, 1947 −144 ± 34, 1984 +23 ± 35 min (1921 and 1952 are marginal; 1899, 1928 and 1970 are unconstrained). These points were fitted together with ASAS-SN, Gaia and the 8 TESS sectors (15 points).
  - Constant period: χ² 571 (13 dof). **Circular LTTE: χ² 15.9 (10 dof), P₃ ≈ 25 yr, semi-amplitude ≈ 38 min (a₁₂ sin i ≈ 4.6 AU).** A second family sits at P₃ ≈ 36 yr (amplitude ≈ 70 min, χ² 18.6), and the eccentric fit runs to e → 0.95 (overfit, unphysical). The orbit is **not unique**: the modern TESS/Gaia curvature drives it, and the plate points mainly check it. 1947 (−144) sits ~3σ below the 25-yr curve. Dropping 1947 gives the same P₃ (χ² 10.8).
  - **Implications (inferred):** the mass function at 25 yr is f(m₃) ≈ 0.16 M☉, so m₃ sin i ≳ 1.5 M☉ (36 yr gives more). A tertiary that massive would supply roughly 10–20% of the optical light, which bears on T₁, the dilution and l₃ (the fits so far fix l₃ = 0). Its photosphere still can't make the 22 µm excess. The predicted γ swing is about ±5.5 km/s over 25 yr.
  - **Tests:** a fit with l₃ free; RVs for a γ drift; TESS timings over the next 3–5 years, where the 25- and 36-yr orbits separate by ≳ 20 min around 2030; and Gaia DR4 astrometry.
- The geometry does not move with the offsets. χ²_red ~10 remains, with coherent ingress/egress residuals in every sector (`outputs/candidates/J221843.61+544715.0/J221843.61+544715.0_persector_persectorffi*.png`).

### J2218: third light and refined plate timing (2026-11-17 daily run)

Builds on the "J2218 O−C check" on branch `claude/project-thread-5mcxzc` (draft PR #4). Details and tables in `docs/DAILY_LOG.md` (2026-11-17).

| Test | Result |
|---|---|
| Per-sector fit, l3 = 0 / 0.1 / 0.2 / 0.3 (σ 0.02 depth-scale prior) | χ² 14802 / 14848 / 15005 / 15333; geometry unchanged; Δχ² = prior penalty exactly |
| Plate-series zero points | DASCH rms 0.137 → 0.122 mag; 1947 O−C −144 → −105 min |
| Circular LTTE, decade windows (14 pts) | **P₃ 25 yr, A 39 min, χ² 12.0 / 9 dof**; 36 yr 15.5; 62 yr 22.1; constant P 597 |
| Circular LTTE, 5-yr windows | P₃ ≈ 62 yr, A ≈ 190 min, χ² 14.1 (needs a ≳ 6 M☉ tertiary; implausible, inferred) |
| NSVS 1999 | still blocked; would separate the orbits (−25 / +75 / +250 min) |

- **Verified:** with partial eclipses and per-sector depth scales, third light only rescales the light curve, so TESS cannot measure l3. The 10–20% tertiary implied by the 25-yr orbit is untested by photometry.
- **Inferred:** the third-body reading stands; spectroscopy (γ drift ±5.5 km/s over 25 yr, or tertiary lines) is the decisive test.

### J2218: tertiary SED and limb darkening (2026-11-18 daily run)

| Test | Result |
|---|---|
| SED with a 1.0–2.0 M☉ main-sequence tertiary (`src/checks/j2218_tertiary_sed.py`) | l3(TESS) 0.02–0.21; W4 30.4–30.7× (13.8σ) vs 31.0× without; JHKW1 χ² 32.7–35.9 (38.6 without); d_phot/d_Gaia 1.15–1.27 |
| Per-sector fit, linear LD 0.35 / 0.60 / 0.70 / 0.85 | χ² 14804 / 11781 / **11571 (χ²_red 7.76)** / 12650 (stopped) |
| Quadratic LD (0.15, 0.25) / (0.25, 0.25) | χ² 15012 / 14055 |

- **Verified:** the tertiary leaves the W4 excess unchanged (< 2%).
- **Verified:** stronger limb darkening than the default removes ~22% of the χ²; geometry moves little (incl 78.05°, k 0.348, q 0.324, T₂/T₁ 0.710 at u 0.7).
- **Inferred:** u 0.7 is high for the 9,500 K primary; a per-star LD law is the next test. Coherent secondary ingress/egress residuals remain.

### J2218: per-star limb darkening and irradiation (2026-11-19 daily run)

![J2218 LD grid](../outputs/candidates/J221843.61+544715.0/J221843.61+544715.0_ld_grid.png)

*χ² of the per-sector fit over 13 (u₁, u₂) pairs, irradiation on. The best points sit at unphysical values (u₁ ≈ 0.7, u₂ → 0); the gray bands are the expected values.*

| Fit (per-sector, Roche, q free, 1514 bins) | χ² (χ²_red) | incl | k | T₂/T₁ | q |
|---|---:|---:|---:|---:|---:|
| 11-17 baseline: irradiation on, u 0.35 both | 14803.6 (9.92) | 77.25 | 0.341 | 0.709 | 0.346 |
| 11-18: irradiation on, u 0.7 both | 11570.7 (7.76) | 78.05 | 0.348 | 0.710 | 0.324 |
| irradiation on, u₁ 0.7, u₂ 0.0 | 8350.8 (5.60) | 78.32 | 0.354 | 0.712 | 0.333 |
| **irradiation off, u₁ 0.35, u₂ 0.5** | **6867.5 (4.60)** | 77.91 | 0.366 | 0.721 | 0.369 |

![J2218 no-irradiation fit](../outputs/candidates/J221843.61+544715.0/J221843.61+544715.0_persector_persectorffi_noirr_ld1035_ld205.png)

*Best fit so far: physical limb darkening, no reflection. The shoulder residuals now have the opposite sign to the irradiated fits, so the true reflection is partial.*

- **Verified:** the extreme LD values were absorbing an overestimated reflection effect; with irradiation off, normal LD fits best.
- **Verified:** the S16/S17 eclipse-timing offset is LD-independent (+13.0 / +11.5 min with u 0.7 and +12.5 / +11.8 with no irradiation, vs +11.7 / +10.9 with u 0.35; the old S16 value hit the ±12 min scan edge).
- **Inferred:** geometry is stable across all of this (incl 77.9–78.6°, k 0.35–0.37), so none of it affects the W4 excess or the timing result; q (0.32–0.37) is the most model-dependent number.

### J2218: free reflection albedo (2026-11-20 daily run, fits stopped by a container restart)

| Fit (per-sector, Roche, q free, u₁ 0.35 / u₂ 0.5, 1514 bins) | χ² (χ²_red) | alb₂ | incl | k | T₂/T₁ | q |
|---|---:|---:|---:|---:|---:|---:|
| 11-19: reflection off | 6867.5 (4.60) | 0 | 77.91 | 0.366 | 0.721 | 0.369 |
| **11-20: secondary albedo free (75 of 200 evals)** | **4149.4 (2.78)** | 0.41 | 77.87 | 0.370 | 0.710 | 0.396 |
| 11-20: both albedos free (75 evals; alb₁ 0.77) | 4178.1 (2.80) | 0.37 | 77.86 | 0.373 | 0.711 | 0.392 |

- **Verified:** partial reflection (secondary albedo ≈ 0.4, reached from starts at 0.3 and 0.6) is J2218's best model so far; q ≈ 0.39–0.40 now agrees with the Gaia SB1 estimate (inferred).
- Not converged; checkpoints are the `_partial.json` files.

### J2218: converged reflection fit (2026-11-21 daily run)

![J2218 best fit](../outputs/candidates/J221843.61+544715.0/J221843.61+544715.0_persector_persectorffi_albs_final.png)

*Adopted J2218 light-curve model: physical limb darkening (0.35 / 0.5) and a secondary reflection albedo of 0.41. The ±5σ eclipse-shoulder residuals of the earlier fits are gone.*

| Fit | χ² (χ²_red) | alb₁ / alb₂ | incl | k | T₂/T₁ | q | S16 / S17 offset (min) |
|---|---:|---|---:|---:|---:|---:|---|
| 11-17 baseline (u 0.35, full reflection) | 14803.6 (9.92) | 1.0 / 1.0 | 77.25 | 0.341 | 0.709 | 0.346 | +11.7 / +10.9 |
| 11-19 reflection off | 6867.5 (4.60) | 0 / 0 | 77.91 | 0.366 | 0.721 | 0.369 | +12.5 / +11.8 |
| **11-21 secondary albedo free (adopted)** | **4138.9 (2.78)** | 1.0 / **0.41** | 77.87 | 0.370 | 0.710 | 0.396 | +12.3 / +11.6 |
| 11-21 both albedos free | 4120.4 (2.77) | 0.95 / 0.38 | 77.86 | 0.374 | 0.711 | 0.394 | |

- **Verified:** the timing offset that supports the third body survives every light-curve model tried (+11.7 to +13.0 min for S16).
- **Verified:** χ² fell 72% from the 11-17 baseline with almost no change in inclination or radius ratio, so the W4 excess and the SED check (which use the radii and temperatures) are unaffected (inferred, < 1% radius change).

### J2218 uncertainties and SED with adopted radii; J0739 per-sector FFI fit (2026-11-22 daily run)

| J2218 (`_persectorffi_albs_mcmc`, emcee 16×10, indicative) | value |
|---|---|
| q | 0.398 (+0.007/−0.009) |
| secondary albedo | 0.40 (+0.04/−0.02) |
| incl / k / T₂/T₁ | 77.89° / 0.369 / 0.712 |
| SED with adopted radii (R₁ 2.89, R₂ 1.07 R☉) | JHKW1 χ² 38, d_phot/d_Gaia 1.01, W4 30.9× (13.8σ) |

![J0739 per-sector fit](../outputs/candidates/J073937.23-363011.8/J073937.23-363011.8_persector_persectorffi.png)

*J0739 per-sector FFI fit, 7 sectors including the new S109/S110: χ²_red 3.01, with a flat-bottomed secondary (total occultation).*

| J0739 fit | χ² (χ²_red) | incl | k | T₂/T₁ | q |
|---|---:|---:|---:|---:|---:|
| pipeline `_m10` (sector-spread errors, 10-20) | (2.60) | 86.60 | 0.467 | 0.559 | 0.248 |
| **per-sector FFI, full reflection (11-22)** | **3644.1 (3.01)** | 86.84 | 0.471 | 0.476 | 0.282 |
| per-sector FFI, reflection off | 132819 | | | | |

- The J0739 χ²_red values are not comparable between rows (different error models); the per-sector FFI fit is the photon-noise comparison.

### J0739: per-sector FFI fit with the Gaia temperature (2026-11-23 daily run)

![J0739 fit with Gaia T](../outputs/candidates/J073937.23-363011.8/J073937.23-363011.8_persector_persectorffi_gteff.png)

*J0739 per-sector fit at the Gaia temperature (13,856 K), 7 sectors: χ²_red 1.76, total secondary eclipse.*

| J0739 fit | χ² (χ²_red) | incl | k | T₂ | q | SED: JHKW1 χ², d_phot/d_Gaia, W4 |
|---|---:|---:|---:|---:|---:|---|
| per-sector, T₁ 12,470 K (`_persectorffi2`) | 2934.2 (2.42) | 86.28 | 0.486 | 5,980 K | 0.275 | 4.5, 1.05, 5.20× (17.2σ) |
| per-sector, T₁ 13,856 K Gaia (`_persectorffi_gteff`) | 2125.6 (1.76) | 86.69 | 0.478 | 6,305 K | 0.306 | 1.5, 1.21, 5.38× (17.3σ) |
| **same, continued (`_persectorffi_gteff2`, converged)** | **1956.9 (1.62)** | 86.61 | 0.481 | 6,289 K | 0.303 | **1.5, 1.22, 5.38× (17.3σ)** |
| emcee 16×10 from `_gteff2` (`_persectorffi_gteff_mcmc`, 11-24; median ±1σ) | χ² scale 1.62 | 86.61 +0.06/−0.07 | 0.481 +0.005/−0.003 | T₂/T₁ 0.455 ±0.004 | 0.302 +0.009/−0.007 | unchanged |

- **Verified:** J0739 now passes every light-curve and SED criterion with the photon-noise per-sector errors (χ²_red 1.62 < 5; JHKW1 χ² 1.5; d ratio 1.21; W4 17σ). Its remaining caveat is the extended W4 source (20.4″ vs PSF 15.9″).
- **Verified:** eclipse times in all 7 sectors (2018–2025) agree within ±0.5 min; no third-body signal of the J2218 kind.


### Tier A: TESS sectors available on the AWS mirror (2026-12-01 daily run)

`src/checks/tess_sector_inventory.py` lists each tier-A star's TESS sectors (tess-point), checks the AWS cube, and checks whether the sector is in `ffi/<des>_raw.txt` (`outputs/crossmatch/tierA_tess_sector_inventory.csv`). The five fitted stars (J0739, J1419, J1604, J2218, J2312) already use every mirrored sector. Seven stars have no FFI light curve yet but have cubes on AWS: J2209 (9), J2235 (7), J0459 (4), J1732 (4), J0245 (3), J0332 (3), J2239 (3). J2209 is next because its W4 excess is robust and point-like.

### J2209: FFI per-sector fit (2026-12-02 daily run)

J2209 = J220912.52+582025.0 (point-like robust W4, 2.5×). FFI light curve from 8 good sectors (S17 dropped: aperture on a bleed column). Per-sector Roche fit, T₁ 3350 K:

| Fit | χ² (χ²_red) | incl | r_sum | k | T₂/T₁ | q | depth scale b |
|---|---:|---:|---:|---:|---:|---:|---:|
| binned QLP pipeline fit (10-03; sector-scatter errors) | 155.7 (1.03) | 65.40 | 0.604 | 1.048 | 0.924 | 0.947 | n/a |
| **per-sector FFI, white-noise errors (`_persectorffi2`)** | **9527.3 (7.70)** | 70.94 | 0.648 | 0.997 | 0.932 | 0.9465 fixed | 0.20 |
| same, q free (`_persectorffi2_q`) | 9540.2 (7.72) | 70.92 | 0.647 | 0.995 | 0.932 | 0.9465 | 0.20 |

- **Verified:** J2209 fails the photon-noise criterion (χ²_red 7.70); W-shaped in-eclipse residuals (±10σ) in every sector.
- **Inferred:** b ≈ 0.20 means ~80% of the FFI aperture flux is from other stars, so the geometry is degenerate with dilution. Needs the TIC contamination ratio and Gaia neighbors (PC), which also tell whether the crowding reaches the WISE photometry.

### J2209 limb darkening and eccentricity; J2235 FFI fit (2026-12-03 daily run)

| Star / fit | χ² (χ²_red) | incl | k | e cos ω / e sin ω | note |
|---|---:|---:|---:|---|---|
| J2209 `_persectorffi2` (LD 0.5, circular) | 9527.3 (7.70) | 70.94 | 0.997 | 0 / 0 | 12-02 |
| J2209 `_persectorffi3_ld085` (LD 0.85, circular) | 8305.8 (6.71) | 71.75 | 1.071 | 0 / 0 | |
| **J2209 `_persectorffi3_ld070_ecc` (LD 0.7, eccentric; 50 evals, partial)** | **6973.4 (≈ 5.65)** | 71.89 | 1.055 | −0.0002 / −0.020 | still descending |
| J2235 `_persectorffi` (plain, 7 sectors) | 105,444.5 (107.8) | 63.30 | 1.499 | 0.146 / 0.513 | baseline drifts |
| J2235 `_persectorffi_lb3` (cubic per-eclipse baselines) | 14,430.1 (43.5) | 70.77 | 1.888 | 0.132 / 0.627 | not converged, unphysical k |

- **Verified:** J2209 nears the photon-noise criterion once LD is raised and a small e sin ω (−0.02) is allowed; its FFI eclipses stay ~5× diluted (depth scale 0.19).
- **Verified:** J2235's FFI eclipse depth matches QLP (no dilution); its timing is flat; it fails the light-curve criterion so far (χ²_red 43.5).

### J2209 passes the light-curve criterion; J2235 continued (2026-12-04 daily run)

| Star / fit | χ² (χ²_red) | incl | k | e cos ω / e sin ω | note |
|---|---:|---:|---:|---|---|
| **J2209 `_persectorffi4_ld085_ecc`** (LD 0.85, 125 evals, partial) | **5662.4 (4.58)** | 72.70 | 0.959 | 0.0003 / −0.025 | passes < 5; still descending |
| J2209 `_persectorffi4_ld07_ecc` (LD 0.7, 125 evals, partial) | 5759.1 (4.66) | 74.75 | 0.857 | −0.0009 / −0.033 | geometry differs from LD 0.85 |
| J2235 `_persectorffi_lb3v2` (ntri 400) | 12,564.3 (37.8) | 74.91 | 0.194 | 0.159 / 0.370 | physical, fails |
| J2235 `_persectorffi_lb3v2_n1500` (ntri 1500, 80 evals) | 9,720.2 (29.3) | 77.08 | 0.331 | 0.140 / 0.511 | T₂/T₁ jumps to 0.68 |

- **Verified:** J2209 passes the photon-noise light-curve criterion with LD 0.85 and a small eccentricity, but the FFI eclipses are ~5× diluted (depth scale 0.19) and LD 0.7 gives a different geometry at Δχ² +97, so its radii are not yet reliable for the SED.
- **Verified:** J2235 still fails (best χ²_red 29.3); mesh resolution changes its χ² by ~50%.

### J2209 and J2235 per-sector fits continued (2026-12-05 daily run)

| Star / fit | χ² (χ²_red) | incl | k | T₂/T₁ | e cos ω / e sin ω | note |
|---|---:|---:|---:|---:|---|---|
| **J2209 `_persectorffi5_ld07_ecc`** (LD 0.7, partial) | **5407.6 (4.38)** | 75.36 | 0.839 | 0.915 | 0.0005 / −0.033 | passes; still descending |
| J2209 `_persectorffi5_ld085_ecc` (LD 0.85, partial) | 5579.5 (4.52) | 72.90 | 0.955 | 0.918 | 0.0001 / −0.026 | passes; flat |
| **J2235 `_persectorffi_lb3n_n1500b`** (±0.04 phase windows, ntri 1500) | **496.8 (3.36)** | 74.90 | 0.347 | 0.706 | 0.146 / 0.500 | primary fit; secondary dip missed |

- **Verified:** J2209 passes the photon-noise criterion at both LD values; its geometry is not yet unique and its FFI eclipses are ~5× diluted.
- **Verified:** J2235's primary eclipse fits at χ²_red 3.36 in the narrow windows, but the shallow secondary is not reproduced, so its light-curve check is provisional.

### J2209 converging, J2235 parked, J0459 FFI fit (2026-12-06 daily run)

| Star / fit | χ² (χ²_red) | incl | k | T₂/T₁ | q | note |
|---|---:|---:|---:|---:|---:|---|
| **J2209 `_persectorffi6_ld07_ecc`** (LD 0.7, e sin ω −0.033) | **5377.7 (4.35)** | 75.59 | 0.839 | 0.915 | 0.9465 | passes; nearly converged |
| J2235 `_persectorffi_lb3n_v2` (pipeline orbit start) | 1554.9 (10.51) | 80.53 | 0.424 | 0.430 | 0.8 | worse than 12-05 (3.36); secondary missed |
| J0459 `_persectorffi` (4 FFI sectors, q free) | 6917.8 (8.46) | 66.26 | 0.739 | 0.473 | 0.890 | fails; still descending |

- **Verified:** J0459's TESS sector 1751 is real January 2026 data, shallower (depth scale 0.78) than its other sectors.

### J2209 timing and SED; J0459 passes; J1732 started (2026-12-07 daily run)

| Star / fit | χ² (χ²_red) | q | incl | k | T₂/T₁ | SED / note |
|---|---:|---:|---:|---:|---:|---|
| **J2209 `_persectorffi6_ld07_ecc_final`** | 5377.7 (4.35) | 0.9465 | 75.59 | 0.839 | 0.915 | JHKW1 χ² 6.3, **W4 2.65× (7.3σ)**; timing flat (dP 0.24 s) |
| **J0459 `_persectorffi2_ecc`** (partial, 125 evals) | **3725.4 (≈ 4.57)** | 0.896 | 66.47 | 0.746 | 0.476 | passes; SED not yet redone |
| J1732 `_persectorffi` (partial, 75 evals) | 19,019.5 (≈ 25.6) | 0.317 | 75.65 | 0.718 | 0.812 | fails so far |

- **Verified:** J2209's W4 excess is unchanged with the per-sector radii (2.65× vs 2.63×); its light-curve modeling is done, with the FFI dilution (depth scale 0.19) as the open caveat.
- **Verified:** J0459 passes the photon-noise light-curve criterion once a small eccentricity is allowed.

### J0459 passes; J1732 plateau; J0245 period correction (2026-12-08 daily run)

| Star / fit | χ² (χ²_red) | note |
|---|---:|---|
| **J0459 `_persectorffi3_ecc`** | **3689.1 (4.52)** | passes; converged; timing and SED next |
| J1732 `_persectorffi2` | 18,344.4 (24.66) | fails; plateau |
| J0245 `_persectorffi_p2` (P 6.8635826 d) | 910,585 (1858) | QLP period 3.9e−4 d too long (verified by eclipse timing); geometry needs a fresh fit |

### J0459 passes all checks; J1732 and J0245 still fail (2026-12-09 daily run)

| Star / fit | χ² (χ²_red) | SED / note |
|---|---:|---|
| **J0459 `_persectorffi3_ecc`** | 3689.1 (4.52) | JHKW1 χ² 18.2, d ratio 1.08, **W4 3.29× (8.9σ)**; timing flat (dP 0.14 s) |
| J1732 `_persectorffi3_ld025` (partial) | 17,951.1 (≈ 24.1) | fails; plateau |
| J0245 `_persectorffi_p2roche2` | 61,022.4 (125.3) | fails; q 2.80 unphysical |

- **Verified:** J0459 joins J0739, J2218, J1419 and J2209 as passing the photon-noise light-curve and SED criteria (W4 model-dependent against structured background, 11-15).

### J0332 and J2239 FFI fits; J0245 inverted-q restarts (2026-12-11 daily run)

| Star / fit | χ² (χ²_red) | Key parameters / note |
|---|---:|---|
| J0245 `_persectorffi_qinvA` (q start 0.36) | 92,910.2 (190.8) | q returns to 1.16; worse than `_p2roche2` (125.3) |
| J0245 `_persectorffi_qinvB` (q 0.36, k 1.0) | 211,860.5 (435.0) | q 0.15; worse |
| J0332 `_persectorffi` (from grazing pipeline result) | 49,278.2 (109.3) | incl 66; V-shaped model vs flat-bottomed data |
| **J0332 `_persectorffi_freshC`** | 6040.2 (**13.39**) | incl 89.4, k 0.16, q 0.057, T₂/T₁ 0.02–0.05 (dark secondary; not physical as fitted); fails |
| J2239 `_persectorffi` | 7791.3 (16.61) | from `_noirr2`, 150 evals |
| **J2239 `_persectorffi2`** | 4302.4 (**9.17**) | incl 76.7, k 1.35, T₂/T₁ 0.60, q 1.16; still improving; fails < 5 so far |

- **Verified:** both new FFI light curves have 3 sectors (J0332 S18/S59/S86, 22,325 points; J2239 S16/S17/S24, 3,468 points). J0332's eclipses are both flat-bottomed (primary 0.07, secondary 0.025).
- **Verified:** the J0245 q > 1 solution is not a start artifact: a q 0.36 start drifts back above 1.
- **Inferred:** J0332's best fit uses a nearly dark, irradiated companion to make the secondary eclipse; an unmodeled out-of-eclipse asymmetry (spot or O'Connell effect) likely drives that. Neither star has a passing light-curve model yet.

### J2239 converges at 7.3; J0332 geometry tests; J0245 parked (2026-12-12 daily run)

| Star / fit | χ² (χ²_red) | Key parameters / note |
|---|---:|---|
| **J2239 `_persectorffi3`** | 3419.9 (**7.29**) | incl 77.7, k 1.40, T₂/T₁ 0.59, q 1.12, e sin ω −0.086; converged (`_persectorffi4` +0) |
| J2239 `_persectorffi_albs` | 3614.5 (7.72) | alb₂ 0.99; no better |
| **J0332 `_persectorffi_albs`** | 5955.4 (**13.23**) | alb₂ 0.99, T₂/T₁ 0.05, k 0.17, q 0.06 (dark irradiated companion) |
| J0332 `_persectorffi_noirr` | 59,992.4 (133.0) | reflection off: far worse |
| J0332 `_persectorffi_kbigF2` (small hot star, k ≈ 6, T₁ 10,465 K) | 17,353.8 (38.5) | still improving when stopped |
| J0332 `_persectorffi_kbigE` (same, T₁ 17,028 K) | 24,279.4 (53.8) | |

- **Verified:** neither J2239 nor J0332 reaches χ²_red < 5. J2239 has converged at 7.29.
- **Verified:** J0332's best family needs reflection (χ²_red 13.2 with, 133 without).
- **Inferred:** both stars show out-of-eclipse asymmetries that a spot-free model can't fit, which likely sets their floors. J0245 is parked at 125.3.

### J2239 SED weakens below 5σ; J0332 parked (2026-12-13 daily run)

| Star / check | Result |
|---|---|
| J2239 timing (`_timing_persectorffi3`) | shifts +2.1 / −1.1 / −2.7 min (S16/S17/S24), dP −3.3e−5 ± 2.2e−5 d; flat |
| **J2239 SED (`_persectorffi3_sed`)** | JHKW1 χ² 9.1; d_phot/d_Gaia **0.46 (fails)**; **W4 1.75× (4.8σ, fails ≥ 5σ)**; W3 0.85× |
| J0332 `_persectorffi_kbigF4` (small hot star + giant) | χ² 14,901.5 (χ²_red 33.0); k 5.95, q 1.50; plateau |
| J0332 `_persectorffi_kbigG` (k ≈ 4 start) | χ² 17,778.8 (39.4) |
| J0332 best overall `_persectorffi_albs` | χ²_red 13.23 (dark irradiated companion; not physical) |

- **Verified:** J2239's W4 excess against the fitted two-star photosphere is 1.75× at 4.8σ, below the 5σ survival cut; the pipeline value was 1.89×. Its distance check also fails (0.46).
- **Inferred:** with no compact W4 peak after nebula modeling (11-15) and now < 5σ, J2239 is the weakest tier-A candidate; demoting it is Kyle's decision.
- J0332 is parked at χ²_red 13.2 (no physical solution < 5 in either geometry family).

### J2209 and J0459 emcee (2026-12-14/15 daily runs)

16 walkers × 10 steps, resumed from the 5-step checkpoint; short chains, so the errors are indicative.

| Parameter | J2209 `_persectorffi6_ld07_ecc_mcmc` | J0459 `_persectorffi3_ecc_mcmc` |
|---|---|---|
| χ² scale / acceptance | 4.35 / 0.34 | 4.52 / 0.29 |
| incl (°) | 75.60 +0.04 / −0.01 | 66.49 +0.09 / −0.02 |
| r_sum | 0.6384 +0.0008 / −0.0006 | 0.5162 +0.0003 / −0.0002 |
| k | 0.837 ± 0.003 | 0.746 ± 0.002 |
| T₂/T₁ | 0.915 ± 0.002 | 0.475 ± 0.003 |
| e sin ω | −0.033 ± 0.001 | −0.015 ± 0.001 |
| q | 0.9465 (fixed) | 0.895 +0.004 / −0.008 |

- **Verified:** both posteriors sit on the adopted optima, so the SED inputs (radii) used for the W4 checks are stable at the < 1% level.

### J2312 longer emcee (12-24)

| Star | Run | χ² (χ²_red) | Result | Status |
|---|---|---|---|---|
| J2312 | emcee 16×70 on `_s16fit` (`_s16mc`) | 4538.9 (7.15) | q 0.600 ± 0.004, incl 82.90 +0.06/−0.04, k 0.560 +0.003/−0.002, T₂/T₁ 0.936 | medians match 16×10; not converged (acceptance 0.10) |

### J2312 response surface at a fine mesh (12-25; replaces the 12-24 row)

| Star | Run | χ² at ntri 5000 | Result | Status |
|---|---|---|---|---|
| J2312 | 156 models + 4 checks, ntri 5000 (`_response_surface_n5000`) | 4582.6–4609.4 along the new valley; `_s16fit` 4736.4 | incl 82.05 +0.41/−0.30, k 0.525 +0.016/−0.012, q 0.459 +0.037/−0.034, r_sum 0.2914 +0.0024/−0.0032, T₂/T₁ 0.936 ± 0.001 | interim: low-inclination side not bounded; SED not redone |

The 12-24 and earlier J2312 emcee errors (ntri 1500) are invalid: mesh noise of 40–61 in χ² trapped the walkers.

### Fine-mesh refits (12-26; replace the 12-25 row and the 16×10 emcee errors)

| Star | Run | χ² (same mesh: old → new) | Result | W4 excess | Status |
|---|---|---|---|---|---|
| J2312 | 323 models, ntri 5000 (`_response_surface_n5000_mc`) | 4736.4 → 4572.0 | incl 81.66 +0.58/−0.64, k 0.524 +0.020/−0.019, q 0.413 +0.052/−0.053, r_sum 0.2944 +0.0052/−0.0045, T₂/T₁ 0.937 ± 0.002 | unchanged | **final** (T₁, l3, LD fixed) |
| J0739 | 88 models, ntri 1500 (`_response_surface_n1500`) | 1834.6 → 1523.4 (best sampled point) | incl 84.32 ± 0.30, k 0.463 ± 0.007, q 0.260 ± 0.008 | 5.39× (17.3σ) | interim |
| J2218 | 99 models, ntri 1500 (`_response_surface_n1500`) | 4055.5 → 3947.5 (ntri 5000) | incl 77.96 ± 0.51, k 0.377 ± 0.009, q 0.406 ± 0.038, albedo 0.402 ± 0.009 | 30.9× (13.8σ) | interim |
| J0459, J2209 | scans only | – | χ² jitter 45 and 12 (χ²_red 4.5, 4.4) | – | emcee errors invalid; refit pending |
| J1419 | scans only | – | χ² varies 1413–1519 over ntri 1500–5000 | – | refit at ntri 5000 pending |

### Adaptive refits (12-27; replace the J0739 and J2218 rows of 12-26)

| Star | Models | χ² (same mesh: old → new) | Result | W4 excess | Status |
|---|---|---|---|---|---|
| J0739 | 200, ntri 1500 | 1818.6 → 1526.7 (ntri 5000) | incl 84.29 +0.16/−0.15, k 0.463 ± 0.003, q 0.259 ± 0.004, r_sum 0.5042 ± 0.0007, T₂/T₁ 0.458 ± 0.001 | 5.39× (17.3σ) | **final** (T₁, l3, LD fixed) |
| J2218 | 136, ntri 3000 | 4100.9 → 3842.9 | best model incl 78.44, k 0.388, q 0.448 | 30.9× (13.8σ) | interim; high-q side not bounded |
| J0459 | 98, ntri 1500 | 3892.1 → 3081.8 | best model incl 65.20, k 0.765, q 0.751, T₂/T₁ 0.528 | 3.30× (8.9σ) | interim; still improving |
| J2209 | 87, ntri 1500 | 5438.6 → 4295.5 | best model incl 80.14, k 0.781 (q fixed 0.9465) | 2.67× (7.3σ) | interim; still improving |
| J1419 | 11, ntri 5000 | 1430.6 (no gain) | – | not redone | barely started |

### Adaptive refits, continued (12-28; replace the 12-27 rows of these four stars)

| Star | Models | χ² (same mesh: old → best) | Interim result | W4 excess | Status |
|---|---|---|---|---|---|
| J0459 | 231, ntri 1500 | 3892.1 → 2758.8 | incl 63.4 ± 0.2, k 0.776 ± 0.022, q 0.540 ± 0.047, T₂/T₁ 0.582 ± 0.006 | 3.32× (8.9σ) | interim; low-q side to check |
| J2209 | 201, ntri 1500 | 5438.6 → 3225.0 | best model incl 85.6, k 0.796, r_sum 0.660 (q fixed 0.9465) | 2.68× (7.3σ) | interim; still improving, near Roche limit |
| J2218 | 313, ntri 3000 | 4100.9 → 3828.6 | incl 79.6 ± 0.7, k 0.418 ± 0.022, q 0.57 ± 0.09 | 30.8× (13.8σ) | interim; q 0.44–0.58 equally good |
| J1419 | 59, ntri 5000 | 1430.6 → 1410.2 | incl 89.77 ± 0.32, k 0.512 ± 0.003 | 2.88× (8.5σ) | adopted fit holds; errors larger |

### Adaptive refits, 12-29 (replace the 12-28 rows)

| Star | Models | χ² (same mesh: old → best) | Result | W4 excess | Status |
|---|---|---|---|---|---|
| J2218 | 305, ntri 3000 | 4055.5 → 3842.1 (ntri 5000) | incl 79.82 ± 0.31, k 0.420 ± 0.008, q 0.591 ± 0.037, T₂/T₁ 0.713 ± 0.001 | 30.8× (13.8σ) | final for LD 0.35/0.50; u₁/u₂ 0.45/0.45 fits better (surface χ² 3494 vs. 3955, both ntri 1500) |
| J0459 | 361, ntri 1500 | 3892.1 → 2758.8 | incl 63.39 ± 0.17, k 0.767 ± 0.014, q 0.526 ± 0.036, T₂/T₁ 0.582 ± 0.005 | 3.32× (8.9σ) | converged; ntri 5000 check pending |
| J1419 | 101, ntri 5000 | 1430.6 → 1410.2 | incl 89.62 ± 0.41, k 0.513 ± 0.003 | 2.88× (8.5σ) | adopted fit holds |
| J2209 | 287, ntri 1500, q free | 5438.6 → 1724.4 | surface: incl 87.2, k 0.926, q 1.38, r_sum 0.665 | 2.65× (7.3σ) | not final; primary at the Roche limit |
| J2312 | no new models | | sector systematic ~1.3° in incl, ~0.04 in k (S57 left out) | unchanged | final (12-26) |

J2218's light-curve q (0.59) disagrees with the Gaia K₁ (q ≈ 0.40 for an assumed M₁ of 2.31 M☉). See `docs/DAILY_LOG.md`, 12-29.

### Physical-depth check and refits, 12-30 (replace the 12-26 J2312 and 12-29 J2218 rows)

| Star | Pair / star light | Result | W4 excess | Status |
|---|---|---|---|---|
| J2312 | 1.43 (12-26 fit), 1.13 (new) | incl 83.54 ± 0.22, k 0.545 ± 0.010, q 0.645 ± 0.028 (0.62–0.89 with free LD), T₂/T₁ 0.937 | 3.55× (12.6σ) | 12-26 values rejected as unphysical |
| J2218 | 0.80 | q ≈ 0.41 preferred (Gaia K₁, 14% third light): incl 78.2, k 0.380; light curve alone 0.56 ± 0.04 | 30.9× (13.8σ) | errors with the K₁ prior pending |
| J0739 | 1.06 | 12-27 values; LD systematic 1° in incl, 0.014 in k, 0.03 in q | 5.39× (17.3σ) | final |
| J1419 | 1.03 | adopted fit | 2.88× (8.5σ) | final |
| J0459 | 0.72 | 12-29 values, verified at ntri 5000 (3851.4 → 2796.8) | 3.32× (8.9σ) | third light unexplained |
| J2209 | 0.27 | geometry not usable | 2.65× (7.3σ) | excess can't be assigned to the pair yet |

Eclipse centroids are within ~6″ of all targets (one J0459 sector 9 ± 5″). See `docs/DAILY_LOG.md`, 12-30.

### Refits and SED checks, 12-31 (replace the 12-30 rows of these stars)

| Star | Result | W4 excess | Status |
|---|---|---|---|
| J0459 | incl 62.93 ± 0.20, k 0.453 ± 0.014 (0.44–0.49), q 0.177 ± 0.010 (0.16–0.21), T₂/T₁ 0.504 ± 0.010; no third light needed | 3.42× (9.0σ) | χ² 2796.8 → 2468.5 (ntri 5000); the 12-29 fit was a local minimum |
| J2218 | incl 78.36 ± 0.13, k 0.380 ± 0.003, q 0.415 ± 0.010 (Gaia K₁ prior), T₂/T₁ 0.7133 ± 0.0008, 14% third light | 30.9× (13.8σ) | light curve done |
| J2209 | light is ~6,600–7,000 K behind A_V ≈ 5, not 3350 K; masses, radii and distance from 3350 K are invalid | 2.6–3.8× (≥ 7σ) for every split | owner of the excess unknown |
| J2239 | 12-13 "4.8σ" used a photosphere that is too bright | 2.2× (6.0σ) from W1−W4 | stays in tier A; light-curve and distance checks still fail |

Reddened SED fits of all 12 tier-A stars: `outputs/crossmatch/tierA_reddened_sed.csv`. See `docs/DAILY_LOG.md`, 12-31.

### Robustness checks (01-01; no adopted value changes)

| Star | Test | Result | Status |
|---|---|---|---|
| J0459 | secondary albedo free; sector 71 left out (ntri 1500, whole star's light) | k 0.444 ± 0.011 and 0.43–0.45, q 0.179 ± 0.012 and 0.155–0.158; adopted 0.453 ± 0.014 and 0.177 ± 0.010 | light curve done; most misfit is in S71 (χ²_red 1.25 without it) |
| J0739 | radius ratio pulled to 0.38 and 0.56 | both slide back toward 0.463; χ² 1604 and 1686 against 1506 | no second minimum found |
| J2209 | T₁ 6800 K, detached | stops at the Roche limit; best χ² 2258 (1724 at 3350 K) | needs a near-contact model |
