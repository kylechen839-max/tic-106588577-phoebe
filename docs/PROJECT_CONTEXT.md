# Project Context and Handoff (DD × EB search, PHOEBE modelling)

Last updated: 2026-10-02. Written so that a new Claude session (Claude Code, or a claude.ai Project) can pick up this work without the original chat.

## How to recreate this session in a project

**claude.ai Project:**
1. Create a Project and paste the "Project instructions" block below into its custom instructions.
2. Upload these files as project knowledge:
   - `docs/PROJECT_CONTEXT.md` (this file)
   - `docs/DD_EB_CROSSMATCH.md`
   - `docs/J1122_EPHEMERIS_CORRECTION.md`
   - `docs/ECB_TESTDATA_LITERATURE_COMPARISON.md`
   - `docs/J1122_SECTOR_ISOLATED_MODELING.md`
   - `README.md`
   - `outputs/crossmatch/dd1_candidates_scored.csv` (optional, 600 KB)
3. Start the first chat with: "Read PROJECT_CONTEXT.md and continue from 'Open tasks'."

**Claude Code:** open the repo (`~/Documents/repos/tic-106588577-phoebe`). `CLAUDE.md` at the repo root points here and loads automatically.

### Project instructions (paste into the Project)

```
This project models eclipsing binaries (EBs) that are also Disk Detective (DD) infrared-excess
targets, using TESS photometry and PHOEBE 2.4.22. Goals: (1) find DD1.0 / DD2.x objects that are
catalogued EBs, (2) run sanity checks on each match (WISE quality, blackbody SED excess, dust vs
free-free, Gaia crowding, TESS contamination, object type, WISE images), (3) build PHOEBE models for
the candidates that pass the blackbody and photometry checks, with the established pipeline
(grid -> Nelder-Mead -> emcee -> high-res recompute -> post-fit photometry + binary-blackbody SED check).
Repo: github.com/kylechen839-max/tic-106588577-phoebe. Read docs/PROJECT_CONTEXT.md first.
Be explicit about what is verified vs. assumed; report chi2/residual numbers, not adjectives.
```

## Background

- Repo: `tic-106588577-phoebe`. The original target is TIC 106588577 = WISE J071951.40−240400.6 (J0719), a hot EB with a debris-disk-like W3/W4 excess. J112238.89−592027.5 (J1122) is the second target.
- The PHOEBE workflow (fold/bin → grid → bounded optimiser → emcee → high-res) was validated on V501 Mon, which recovered published parameters, and on W UMa (`docs/ECB_TESTDATA_LITERATURE_COMPARISON.md`).
- **DD1.0** = Disk Detective 1.0 subject lists `WZ_subjects_*.txt` (AllWISE + 2MASS photometry, IPAC tables), from `~/Downloads/WZSubs.zip`.
- **DD2.x** = `DDv2.1_Wise_Ids.txt` (AllWISE designations only), from `~/Downloads/DDv2.1_Wise_Ids.txt.lf`.
- `EB_WiseID.txt.lf` (7,827 IDs) is an older EB list of unknown origin. Only 6 entries are DD1 objects: J0719, J1122, J0136+62, J2039+46, J2052+44 and J2219+61.

## Environment

| Item | Value |
|---|---|
| Repo checkout | `~/Documents/repos/tic-106588577-phoebe`, branch `dd-eb-crossmatch-2026-10-02` |
| PHOEBE env | `~/phoebe-env/bin/python` (Python 3.11, phoebe 2.4.22, emcee, corner, scipy). **No pandas, no astroquery. Do not pip-install into it**, because it could upgrade numpy and break PHOEBE. |
| Analysis env | `.venv-tess/` in the repo, created from phoebe-env's Python: astroquery, lightkurve, pandas, matplotlib, tabulate (gitignored) |
| Machine | macOS, 12 cores, about 1–2.5 s per PHOEBE evaluation at 400 triangles with ~200 bins. Run up to ~11 fits in parallel. |
| Network services | CDS XMatch (VizieR tables), MAST (lightkurve, TESScut), SkyView (WISE cutouts) |

## Pipeline map

| Step | Script | Output |
|---|---|---|
| Build DD lists | `src/crossmatch/build_dd_catalogs.py` | `outputs/crossmatch/dd{1,2}_targets.csv` |
| Cross-match 16 EB surveys | `src/crossmatch/crossmatch_eb_surveys.py` | `dd*_x_<survey>.csv`, `dd*_eb_matches_long.csv` |
| Sanity checks and tiers | `src/crossmatch/sanity_checks.py` | `dd*_candidates_scored.csv`, `dd*_sed_plots/`, support caches |
| WISE image check | `src/crossmatch/wise_cutouts.py [names]` | `outputs/crossmatch/wise_cutouts/` |
| Tables | `src/crossmatch/make_tables.py` | `tierA_table.md`, `tierB_top40_table.md` |
| Gaia EB-pipeline check | `src/crossmatch/gaia_veb_join.py` | `dd1_gaia_veb.csv` (Gaia veb period, model, depths) |
| Extra targets (J0719, J1122) | `src/crossmatch/support_rows_for_targets.py` | `extra_scored.csv`, `extra_support_allwise.csv` |
| TESS light curves | `src/pipeline/fetch_tess_lc.py --designation --ra --dec --tic --period [--fixed-period]` | `outputs/candidates/<name>/` raw, binned, ephemeris, diagnostic |
| Eclipse timing (O−C) | `src/pipeline/eclipse_timing.py --designation [--old-period --old-t0]` | `<name>_timing.json`, `_oc.png` |
| PHOEBE fit | `~/phoebe-env/bin/python src/pipeline/run_phoebe_candidate.py --designation <name> [--teff --fit-l3 --l3 --eccentric auto/yes/no --tag]` | `<name>_phoebe_result*.json`, `_phoebe_best*.phoebe`, fit and SED plots, grid cache `_grid*.json` |
| Summary | `.venv-tess/bin/python src/pipeline/summarize_phoebe.py` | `outputs/candidates/phoebe_summary.md`, montage |

Everything under `outputs/` is gitignored. Selected results are force-added (`git add -f`), as earlier commits did.

## Key findings so far

1. **Cross-match:** 800 DD1 and 9 DD2 objects match at least one EB survey. After the sanity checks: **DD1 12 tier A / 119 tier B / 669 tier C; DD2 none** (all 9 DD2 matches are M dwarfs with W4 upper limits only).
2. **Best new candidate:** J221843.61+544715.0.
   - 1.669 d detached EB found by 4 independent surveys, 8 TESS sectors.
   - Photospheric through W2, then a ~160 K excess at 18σ (W3) and 14σ (W4), f_IR ≈ 4×10⁻³.
   - Compact W3/W4 source on the star.
3. **Rejected by the WISE image check (nebular contamination):** J1022−62, J2041+46, J1246−65. **Rejected as non-debris:** CW Cep (free-free/Be), the LMC systems J0454−67 and J0537−66 (14 kpc, beam confusion).
4. **J1122 period was wrong.** The old 4.7909785 d gives way to **4.7917045 ± 0.0000058 d** from 7-sector O−C. The old ephemeris shifted S10/S11/S37 eclipses by −1.15/−0.92/+1.34 h, which probably explains the "sector-dependent eclipse bias". TIC also gives J1122 37% TESS contamination and Teff 7705 K (earlier models used l3 = 0 and 6000 K).
5. **J0719 ephemeris is fine:** P = 1.0118518 ± 0.0000003 d (2×10⁻⁶ d from the README value).
6. **Gaia DR3:** the cross-match used the variability classifier (`ECL`). Every match has a `vari_eclipsing_binary` solution, and the Gaia period agrees with other surveys for 96% of them (aliases in the rest).

## Decisions and conventions (keep these unless there is a reason to change)

- Match radius 3″, with separations kept. Independent-survey count maps VSX entries back to their parent survey (Gaia DR3, ASASSN-V, ZTF, ATO, TIC, …).
- **Blackbody check:** the W3 or W4 excess must be ≥ 5σ against both a free blackbody (fit to J,H,Ks,W1) and a blackbody fixed at the TIC Teff, and the band must have AllWISE qph A/B. **Photometry check:** a catalogue-Teff photosphere fits J,H,Ks,W1 with χ² < 60. A 0.03 mag error floor is used throughout.
- **Tier A** requires every critical check plus photosphere, dust over free-free, at least 2 independent surveys, d < 3 kpc, not a YSO, and passing the WISE image check. A failed image check only demotes to B, because the automated S/N is fooled by nebular gradients (J0719 fails it but its image looks fine).
- **Light curves:** SPOC, then TESS-SPOC, then QLP pipeline products (TESScut fallback); per-orbit median normalisation; running-median outlier filter. Bins are sector-consensus medians, ~30 bins across each eclipse, uniform elsewhere. Period doubling only when odd/even depths differ by > 4σ **and** there is no secondary at phase 0.5.
- **PHOEBE:**
  - blackbody atmospheres, linear limb darkening (0.5, or 0.35 above 9000 K), q fixed at 0.8, M1 from a main-sequence Teff relation, sma from Kepler's law;
  - Roche distortion for P < 3 d, otherwise spheres;
  - parameters incl, dt0, r₁+r₂ (R/a), k = r₂/r₁, T2/T1, plus optional l3 and ecosω/esinω (auto-enabled when |φ₂ − 0.5| > 0.01);
  - local optimiser is **Nelder–Mead in normalised coordinates** (scipy bounded Powell was unreliable here);
  - emcee runs 12 walkers × 30 steps with errors inflated so the best χ²_red ≈ 1.
- **Post-fit "passes_all"** requires: χ²_red < 5, |eclipse residual bias| < 3σ, binary-blackbody fit to JHKW1 χ² < 60, photometric/Gaia distance 0.6–1.8, and W3/W4 excess still ≥ 5σ against the binary photosphere.
- Gotchas:
  - `pkill -f` with names containing "+" fails silently because "+" is a regex metacharacter. Escape it or kill by PID.
  - zsh errors on unmatched globs; use `find`.
  - PHOEBE rejects short model labels such as "m" and "x".

## Daily next steps (rewritten by each daily cloud run; last: 2027-01-02)

Cloud runs: if `.venv-phoebe` is missing, run `python3.11 -m venv .venv-phoebe && .venv-phoebe/bin/pip install phoebe==2.4.22 emcee corner scipy matplotlib numpy pandas tabulate`, then `.venv-phoebe/bin/python src/pipeline/build_tess_passband.py`. `.venv-tess` needs `astrocut s3fs tess-point` for the AWS route. **One usage window per day** (Kyle, 2026-10-05): plan fits to finish within ~4.5 h. Do not relaunch after a container restart or once the limit resets; checkpoint and stop. Poll fits by PID (`kill -0`), never with `pgrep -f` on a pattern your own wait loop contains. **Never `git add` `ffi_cutouts/` or `lk_pipeline/cutouts/`** (50 MB FITS each), nor `outputs/j2312_contamination/native/` (67 MB tiles). **χ² is only comparable at the same `--ntri` and `--q`**: J2312 per-sector fits use `--q 0.6 --ntri 1500 --no-smear`; `--ntri 400` changes χ² by ~37%.

**Archive hosts are still blocked from the cloud (11-15); the AWS mirrors work.** That covers TESS FFI cubes via `fetch_tess_ffi_s3.py` and AllWISE Atlas tiles via `wise_atlas_s3.py`, or range reads as in `src/checks/tierA_w4_shape.py`. IRSA SCS cone searches work through WebFetch. Kyle's PC session reaches IRSA/VizieR (CfA mirror) and has pushed J1604 contamination checks and Spitzer MIPS 24 coverage (b419073).

**J1122 work has moved to its own thread** ("Fit J1122 eclipsing binary"); don't run J1122 fits in the daily run unless that thread hands them back.

1. **W4 morphology is now the main discriminator (11-15).** See `docs/DD_EB_CROSSMATCH.md`, the "compact and centred" and "nebula-modeled W4 flux and width" sections.
   - Robust and point-like: J2218 (28.7×) and J2209 (2.5×).
   - Robust but extended: J2312 (18.8″ after nebula removal, PSF 16.2″) and J0739 (20.4″).
   - Model-dependent: the other 8.

   Next, re-derive the stellar parameters of the two point-like ones:
   - J2209: reddened SED fit (T and A_V free), queued on Kyle's PC (`src/crossmatch/sed_extinction_fit.py`), then a PHOEBE refit with the new T₁ and mass.
   - J2218 (second priority since Kyle, 11-17: eclipse timing / third body; base work on branch `claude/project-thread-5mcxzc`, draft PR #4, read via `git worktree add`, never merged or pushed by the daily run). Done 11-17: l3 test (TESS light curve cannot measure l3: Δχ² = depth-prior penalty, geometry unchanged); refined DASCH timing (`src/checks/j2218_dasch_refine.py --root <PR #4 worktree>`): 25-yr circular LTTE preferred (χ² 12.0/9), 36 yr χ² 15.5, not unique. Next:
     Done 11-18: tertiary SED (W4 unchanged, `src/checks/j2218_tertiary_sed.py`); LD scan (best linear u 0.7, χ² 14804 → 11571, χ²_red 7.76; `_persectorffi_ldlin070`). Next:
     Done 11-19: per-star LD (`--ld1`/`--ld2` in `fit_per_sector_dilution.py` and `persector_timing.py`); irradiation on wants unphysical LD (u₁ 0.7, u₂ 0), χ² 8351; **irradiation off with expected LD (0.35/0.5) is best, χ² 6867.5, χ²_red 4.60** (`_persectorffi_noirr_ld1035_ld205`, q 0.369); residuals flip sign, so reflection is partial. Re-timing: S16/S17 +13.0/+11.5 min (u 0.7), +12.5/+11.8 (no irradiation), so the offset is model-independent. Next:
     Done 11-20 (stopped by a container restart at 75–100 evals): `--fit-alb secondary|both` added; secondary albedo free → **χ² 4149.4 (χ²_red 2.78)**, alb₂ 0.41, q 0.396 (`_persectorffi_albs03_ld1035_ld205_partial.json`). Next:
     Done 11-21: fits converged; **adopted `_persectorffi_albs_final` (χ² 4138.9, χ²_red 2.78; alb₂ 0.41, q 0.396)**; both-albedo fit 4120.4 (alb₁ 0.95). Re-timing S16/S17 +12.3/+11.6 min (model-independent). emcee crashed on missing albedo bounds (fixed). Next:
     Done 11-22: emcee 16×10 (q 0.398 +0.007/−0.009, albedo 0.40 +0.04/−0.02); SED with adopted radii (W4 30.9×, d ratio 1.01; `src/checks/j2218_adopted_sed.py`). **12-28:** errors superseded, refit in progress (item 2b): **12-29:** converged, q 0.591 ±0.037 (0.44–0.58 is not equally good, as written 12-28); W4 still 30.8×; S16/S17 offsets +12.6/+11.7 min unchanged. Next:
     (a) retry NSVS (skydot.lanl.gov) and DASCH/Gaia hosts each run (all blocked 11-23 and 11-24, DASCH too); a 1999 NSVS point separates the 25/36/62-yr orbits (−25/+75/+250 min);
     (b) time S122/S129 when they appear (2027);
     (c) optional: a longer emcee (16×30) if Kyle wants quotable errors.
2. **J2312: offline light-curve work is done.** Report (11-23) covers method B (8.5σ) and the getsf-style separation (9.1–11.7σ). The adopted fit was `_s16fit` (χ²_red 7.15, q 0.598), now superseded (12-25, below). W4 after nebula modeling is 11.6–12.5 mJy (2.7–2.9×, 8.3–9.3σ), but the source is slightly extended and sits on a N–S nebular ridge (`j2312_ridge_figure.png`). WISE cannot go further; this needs JWST/MIRI or a WISE HiRes coadd, which only the PC can make (IRSA ICORE).
   Done 12-24: emcee 16×70 on the adopted fit (`_s16mc`, 4 processes, 3.7 min/step) for the Paper3 draft: q 0.600 ±0.004, incl 82.90 +0.06/−0.04, k 0.560 +0.003/−0.002, T₂/T₁ 0.936 ±0.001. Medians match the 16×10 chain, but it is **not converged** (acceptance 0.10, τ ≥ 7 steps, two walkers moved ≤ 2 times). Next:
   **Done 12-25: the 12-24 numbers and all emcee errors at ntri 1500 are superseded.** The mesh makes χ² jump by 40–61 rms between neighboring parameter values at ntri 1500 (5.6–8.6 after scaling by 7.15), so the walkers were trapped at a lucky low point. At ntri 5000 the jitter is 2.7–7.6. A response surface from 156 models at ntri 5000 (`src/checks/j2312_design.sh`, `response_surface.py`, `response_surface_sample.py`) gives **incl 82.05 +0.41/−0.30, k 0.525 +0.016/−0.012, q 0.459 +0.037/−0.034, r_sum 0.2914 +0.0024/−0.0032, T₂/T₁ 0.936 ±0.001**. Real models along the predicted valley give χ² 4583–4609 against 4736 for `_s16fit` at the same mesh. The lowest (4582.6, incl 81.18, q 0.40) is outside the sampled range, so the low-inclination side is not yet bounded. Don't extend `_s16mc`. Next:
   **WRONG, superseded 12-30: the 12-26 values need 1.36–1.43× the star's real light (depth scale > 1), which is impossible. Use the 12-30 values: incl 83.54 ±0.22, k 0.545 ±0.010, q 0.645 ±0.028, r_sum 0.2821 ±0.0016, T₂/T₁ 0.937 ±0.001 (depth scale limited to 1.00 ±0.03; χ² 4703.8 at ntri 5000; `*_response_surface_b_n5000_mc.json`). With free limb darkening q rises to ~0.83, so q is 0.62–0.83 and incl 83.4–84.4 once that is included. W4 3.55×, unchanged.** Old entry: **Done 12-26: J2312 light-curve fit converged.** 167 more models at incl 80.2–82.3 (323 in all, ntri 5000) bound the low-inclination side. **Final values (use these): incl 81.66 +0.58/−0.64, k 0.524 +0.020/−0.019, q 0.413 +0.052/−0.053, r_sum 0.2944 +0.0052/−0.0045, T₂/T₁ 0.937 ±0.002, e cos ω −0.0023 ±0.0002, e sin ω 0.004 ±0.003** (`*_response_surface_n5000_mc.json`, quadratic; χ²_red 7.2; T₁, l3 = 0, LD and the S16 offset fixed). A real model at the medians gives χ² 4572.0 (`_s16fit` 4736.4). SED with the new radii (R₁ 4.47, R₂ 2.30 R☉): JHKW1 χ² 1.7, d ratio 0.95, W4 excess unchanged (catalog W4 3.55× against 3.55× with the `_s16fit` radii). Leaving out S57 shifts incl to 80.40 and k to 0.560 (12-29), so add a sector systematic of ~1.3° and ~0.04. What's left is contamination (PC/archives).
   **Coarse-mesh problem in the other passing stars (12-26, `src/checks/tierA_mesh_noise.sh`): the 16×10 emcee errors of all five should not be quoted.** χ² jitter vs χ²_red: J0459 45 vs 4.5, J2218 19 vs 2.8, J2209 12 vs 4.4 (ntri 400); J0739 is smooth in incl but its fit was off the optimum; J1419 is smooth but its χ² depends on ntri (4605 at 400, 1519 at 1500, 1413–1457 at 2000–3000, 1431 at 5000). Order of work, all with `--design`/`--design-points`, `response_surface.py`, then `SCALE=<χ²_red> STEPS=16000 response_surface_sample.py`:
   (a) **J0739: done 12-27, final values** incl 84.29 +0.16/−0.15, k 0.463 ±0.003, q 0.259 ±0.004, r_sum 0.5042 ±0.0007, T₂/T₁ 0.458 ±0.001 (200 models, ntri 1500; χ² 1526.7 at ntri 5000 against 1818.6 for `_gteff2`; χ²_red 1.26; W4 5.39×, 17.3σ).
   (b) The rest use `src/checks/adaptive_surface.py STAR NTRI DEADLINE_HHMM [BATCH] [MAX_MODELS]` (rejects models over the Roche limit since 12-29). Status 12-29 and next step, in this order:
       **Always check the depth scale first (12-30):** `response_surface.py` prints binary / total light. Above ~1.05 the fit is unphysical; set `BMAX=1 BSIG=0.03 SCALE=<χ²_red>` (and BMAX in `adaptive_surface.py`). `eclipse_absolute_flux.py` checks it on the pixels.
       **Speed:** `--phase-grid 300` (400–600 for P > 3 d) makes models ~4× faster (χ² within 2); `PAR=n` runs a round on n cores.
       **J2209:** the pair is ~27% of the TESS light. **12-31 two-component SED (`src/checks/j2209_two_component_sed.py`): the light is not from a 3350 K star.** With reddening free it is a ~6,600–7,000 K source behind A_V ≈ 5 (χ² 12.4), and a 3350 K pair fits badly (55.6). The T₁ of 3350 K, its M-dwarf masses, radii and 173–192 pc distance are invalid. The W4 excess survives every split (≥ 7σ), but its owner is unknown. BP/RP were reconstructed from an assumed G−RP, so confirm with real photometry and a spectrum. **01-01: detached fits at T₁ 6800 K stop at the Roche limit without converging** (best χ² 2258 eccentric, 4936 circular; 1724 at 3350 K, same mesh). The geometry is the same as at 3350 K (incl 86, k 0.93, q 1.39), so the failure is the detached shape, not T₁. Don't repeat detached fits. **01-02: solved by a semi-detached model in which the hotter star fills its Roche lobe** (`--geometry sd1`, circular, both albedos and limb darkening free): best χ² 1255.6 for 1258 bins at T₁ 3350 K, 1291.6 at 5000 K, 1430.3 at 6800 K, 1309.5 at 10,000 K (ntri 1500; ntri 5000 agrees: 1262.2 and 1315.8). The cooler star filling its lobe fails (2191.4). incl 85.1–86.1, k 1.04–1.19, q 1.8–2.5 (q, k and T₂/T₁ depend on T₁); the other star is at ~79% of its lobe. The light curve alone doesn't fix T₁. **Next:** T₁ from real BP/RP and a spectrum, then `persector_sed.py` with the sd1 model. No more light-curve fits needed until then.
       **J2218: done 12-31 (light curve).** q is set by the Gaia K₁ prior (0.40 ±0.01, M₁ 2.31 M☉ assumed), not by the light curve (free LD gives 0.56 ±0.04). With it, 172 models at ntri 5000: **incl 78.36 ±0.13, k 0.380 ±0.003, r_sum 0.4512 ±0.0010, T₂/T₁ 0.7133 ±0.0008, q 0.415 ±0.010, alb₂ 0.451 ±0.012, u₁ 0.42 ±0.01, u₂ 0.32 ±0.07**, third light 14%, best χ² 3834.8 (`_persector_surface_rv5000_m4100.json`). W4 30.9× (13.8σ). Left: S16/S17 re-timing is optional (offsets have not depended on the model); NSVS/DASCH.
       **J0459: new solution without third light (12-31); 12-29 values were a local minimum.** Holding the depth scale at the whole star's light led to a deeper minimum: χ² 2468.5 against 2796.8 at ntri 5000. With the depth free again, or LD free, it stays there (depth scale 0.89–0.95). **Use incl 62.93 ±0.20, k 0.453 ±0.014, q 0.177 ±0.010, r_sum 0.556 ±0.003, T₂/T₁ 0.504 ±0.010** (`_persector_surface_c5000.json`); other fits span k 0.44–0.49 and q 0.16–0.21, so quote that as the systematic. W4 3.42× (9.0σ). **Confirmed 01-01 (light curve done):** with the secondary's albedo free (k 0.444 ±0.011, q 0.179 ±0.012, albedo at its limit of 1, no better χ²) or without S71 (k 0.43–0.45, q 0.155–0.158), the geometry stays. Left free, both fits ask for more light than the star has (depth scale 1.09 and 1.16 against 0.89), so keep `BFIX`. S71 carries most of the misfit: χ²_red is 1.25 without it, about 3.0 with it. 01-02: that misfit is a smooth ~0.6 mmag out-of-eclipse pattern; a 1.0-d signal (inferred: scattered light) explains S44's extra misfit but only ~20% of S71's. Nothing left to fit.
       **J0739:** free LD gives incl 83.3 (12-27: 84.3), k 0.449, q 0.229, χ² 1480 vs 1506; u₂ 0.11 ±0.04 is low. **01-01: no second minimum found**: fits started and held at k 0.38 and 0.56 both slide back toward 0.463 and are worse there (χ² 1604 at k 0.443, 1686 at k 0.494, against 1506). Use the difference as the LD systematic (1° in incl, 0.014 in k, 0.03 in q).
       **J1419:** adopted fit holds. 01-02: no second minimum found at larger k (started at 0.65 it slides back to 0.52; held near 0.9, χ² ~185,700). Smaller k not run. Nothing further needed.
   (c) When a star's optimum stays put for ~3 rounds: `MAXCHI2=<best + ~400>` with `response_surface.py`, then `SCALE=<χ²_red> STEPS=8000 response_surface_sample.py`, one check at ntri 5000, `persector_sed.py`. For J2218 then redo the S16/S17 timing with the new model.
   (d) In wait loops don't `pgrep` for a string that also appears in a parent shell's command line (cost 1.5 h of analysis time 12-27).
3. **J0739:** the largest robust excess (5.2×, 17σ) at 396 pc, but extended (~13″ ≈ 5,000 AU). Check for a resolved companion or galaxy in the W4 beam (Gaia/Pan-STARRS on the PC). Done 11-22: per-sector FFI fit on 7 sectors (FFI in `outputs/candidates/J073937.23-363011.8/ffi/`; never `git add` its `ffi_cutouts/`), full reflection **χ² 3644.1 (χ²_red 3.01)**, incl 86.84, k 0.471, T₂/T₁ 0.476, q 0.282 (`_persectorffi`, 150 evals). Next:
   Done 11-23: Gaia T₁ 13,856 K fits far better (**`_persectorffi_gteff` χ² 2125.6, χ²_red 1.76**; 12,470 K: 2934.2); timing flat within ±0.5 min over 7 sectors; SED with per-sector radii (`src/checks/persector_sed.py`): W4 5.38× (17.3σ), JHKW1 χ² 1.5, d ratio 1.21. J0739 now passes every fit/SED criterion; the open issue is the extended W4 source. Next:
   Converged 11-23: `_persectorffi_gteff2` χ² 1956.9 (χ²_red 1.62), q 0.303.
   Done 11-24: emcee 16×10 (`_persectorffi_gteff_mcmc`, 2.3 h): q 0.302 +0.009/−0.007, incl 86.61 +0.06/−0.07, k 0.481 +0.005/−0.003, T₂/T₁ 0.455 ±0.004, acceptance 0.28. **Superseded; final 12-27 values are in item 2(a).** SED unchanged (W4 5.39×, 17.3σ).
   (b) on the PC: Gaia/Pan-STARRS sources inside the W4 beam (resolved companion or galaxy?).
4. **J1419: light-curve modeling done (11-27).** With per-eclipse cubic baselines (`src/checks/local_eclipse_baseline.py RAW EPH OUT --order 3`), the corrected period 16.6338312 d (11-26) and linear LD 0.25, the photon-noise per-sector fit reaches **χ²_red 2.49** (`_persectorffi_lb3_pc_ld025`; was 137.3 on 10-28), passing < 5; quartic gives 2.37, so the baseline has converged. Emcee 16×10: incl 90.05 ± 0.03, k 0.515 +0.002/−0.003, T₂/T₁ 1.004. SED unchanged (W4 2.88×, 8.5σ; d ratio 0.92). q is not constrained (fixed 0.8). Open: its W4 is model-dependent against structured background (11-15). J1604 (W4 nebular): **parked 11-30.** Per-sector fit plateaus at χ²_red 6.42 (q free, LD 0.15; `_persectorffi_smear_ld015q2`): the last 25 evals gain 0–22 χ² against the ~1300 still needed for < 5, LD 0.15–0.25 is within Δχ² 51, and q drifts 0.57–0.66 with LD. Remaining residuals are in-eclipse shape (inferred: a model limitation). No further daily runs on it unless Kyle asks.
5. **Tier-A stars without FFI light curves (12-01 inventory, `outputs/crossmatch/tierA_tess_sector_inventory.csv`).** Done 12-02: **J2209** FFI light curve (`fetch_tess_ffi_s3.py --designation J220912.52+582025.0 --ra 332.3021667 --dec 58.3402778 --tic 328749091 --period 1.481211858605622 --outdir outputs/candidates/J220912.52+582025.0/ffi`); S17 has no eclipse (aperture on a bleed column) and is dropped (`ffi/*_raw_noS17.txt`). Per-sector Roche fit (T₁ 3350 K, default LD 0.5) plateaus at **χ²_red 7.70** (`_persectorffi2`, q 0.9465 fixed; q free 7.72; LD 0.3 worse, 8.34), so it fails < 5 with a W-shaped in-eclipse residual. The fitted depth scale b ≈ 0.20 (the FFI eclipse is ~5× shallower than the model; QLP depth 0.15 vs FFI 0.056), i.e. about 80% of the aperture flux is from other stars (inferred; needs the TIC contamination ratio, blocked). Next:
   (a) J2209, done 12-07: adopted `_persectorffi6_ld07_ecc_final.json` (χ²_red 4.35). Per-sector timing: shifts −3.9 to +0.8 min, dP +2.8e−6 ± 2.2e−7 d (0.24 s; negligible). SED with the new radii (R1 1.67, R2 1.40 R☉ at q 0.9465, Kepler sma for an assumed 0.35 M☉ primary): JHKW1 χ² 6.3, **W4 2.65× (7.3σ)**, W3 1.22× (6.6σ); no Gaia distance. J2209's light-curve modeling is done; open issues are the FFI dilution (depth scale 0.19) and the TIC contamination ratio (PC).
   (b) J2235: parked (12-06; best χ²_red 3.36 primary-only, shallow secondary unmodeled).
   (c) J0459, done 12-09: adopted `_persectorffi3_ecc` (χ²_red 4.52). Timing: shifts −1.9 to +3.0 min, dP +1.7e−6 ± 4e−7 d (0.14 s; negligible). SED with the new radii (R1 2.74, R2 2.04 R☉, T₂ 6655 K, assumed MS M1 5.4 M☉): JHKW1 χ² 18.2 (passes), d_phot/d_Gaia 1.08, **W4 3.29× (8.9σ)**, W3 1.19× (5.8σ). J0459 now passes every light-curve and SED criterion. Its W4 is model-dependent against structured background (11-15).
   (d) J1732, 12-09: per-eclipse baselines made it worse (χ²_red 151, q → 0.06; S12 dropped), so they are not the fix. LD 0.25 helps slightly (χ² 17,951 at 75 evals, χ²_red ≈ 24.1); LD 0.6 is worse (19,124). Plateau ≈ 24; parked unless a new idea comes up (residual plots: `_persectorffi2.png`).
   (e) J0245: **parked 12-12.** Inverted-q restarts (12-11) were worse (χ²_red 190.8, 435.0) and q returns above 1; best stays `_persectorffi_p2roche2` (χ²_red 125.3, fails). Revisit only with a new idea (e.g. which star the 8664 K belongs to).
   (f) J0332: **parked 12-13.** Best is the dark irradiated companion, `_persectorffi_albs` χ²_red 13.23 (T₂/T₁ 0.05, not physical). The small-hot-star + giant family plateaus at **33.0** (`_kbigF4`: k 5.95, incl 91.5, T₂/T₁ 0.47, q 1.50; a k ≈ 4 start, `_kbigG`, gives 39.4; albedo free 36.4). Both fail < 5; the unmodeled out-of-eclipse asymmetry (spots) is the likely floor. Revisit only with a spot-capable model.
   (g) J2239: **light curve fails, SED weakens (12-13).** Converged `_persectorffi3` χ²_red 7.29. Timing flat: S16 +2.1, S17 −1.1, S24 −2.7 min, dP −3.3e−5 ± 2.2e−5 d (χ² 1.6, 3 sectors). SED with the fitted radii (`_persectorffi3_sed.json`; R1 3.04, R2 4.27 R☉, T₂ 4865 K, q 1.12): JHKW1 χ² 9.1 (passes), d_phot/d_Gaia 456.7/989.5 = **0.46 (fails)**, **W4 1.75× (4.8σ, below 5σ: fails)**, W3 0.85×. J2239 no longer holds a significant W4 excess with this model; with no compact W4 peak after nebula modeling (11-15), it should drop out of tier A (Kyle's call). **Withdrawn 12-31:** that model is too bright in the infrared (W2 0.89×, W3 0.85× of it), which hides part of the W4 excess. From colors alone the excess is 2.2× (6.0σ from W1−W4, 6.1σ from W2−W4), 2.4× (6.5σ) with a reddened SED. J2239 stays in tier A; its light-curve fit and distance still fail.
   (i) **Done 12-15:** emcee 16×10 for J2209 (`_persectorffi6_ld07_ecc_mcmc`, acc 0.34: incl 75.60 +0.04/−0.01, k 0.837 ±0.003, T₂/T₁ 0.915 +0.002/−0.002, e sin ω −0.033 ±0.001; q fixed 0.9465) and J0459 (`_persectorffi3_ecc_mcmc`, acc 0.29: incl 66.49 +0.09/−0.02, k 0.746 ±0.002, T₂/T₁ 0.475 ±0.003, q 0.895 +0.004/−0.008, e sin ω −0.015 ±0.001). Short chains, so the errors are indicative (same as J0739/J2218/J1419). Every passing tier-A star now has emcee errors (12-26: not to be quoted, mesh noise; see item 2).
   (h) Tier-A FFI work is now done for every star; what's left needs Kyle's PC or archive access (J2312 contamination, J2209 TIC contamination ratio, J0739 resolved companion, J2218 NSVS/DASCH).
6. **J1108−56 and J2048+49: parked.** No detached-EB model fits. **J0009+58:** a YSO dipper candidate; needs a SIMBAD/YSO lookup (PC).
7. **Needs Kyle:**
   - squash-merge PR #2 (large FITS in history);
   - the 081ab9c flag decision;
   - `by_eye_verdict` in `outputs/crossmatch/wise_cutouts/contact_sheets/review_sheet.csv`, then re-score with `.venv-phoebe/bin/python src/crossmatch/sanity_checks.py` and rebuild `candidates_all_in_one.csv`;
   - whether missing-distance stars should fail `c_nearby` (this would move J2209 to tier B).
8. **Candidate tables:** morphology columns added 11-16 (`src/checks/add_morphology_columns.py`); rerun it after any rebuild of `candidates_all_in_one.csv`.

Done: SED check (10-06); DD1.0 criteria, labels and `grade` (10-07); ±10% Teff robustness (10-09 to 10-18); W3/W4 image check (10-16); clip fix (10-18); J2312 e sin ω profile and flux-error check (10-19); white-noise χ², J2312 reflection test, J0739 seeding (10-20); per-sector dilution fitter with injection test (10-21); fitter eccentricity, smearing and dilution prior, J1122 with the TIC prior (10-22); emcee step and chain checkpointing (10-23); J1122 emcee posteriors (10-24, extended to 120 steps 10-25); J1122 l3 sensitivity and 180-step chain (10-26); J2312 contamination checks and background-subtracted excess (10-26); AWS FFI/WISE route, per-sector FFI fits, tier-B TESS check (10-27); J2312 ellipsoidal check and Roche fits, J1419 two-start, tier-B BLS, TESS class in tables, J0136 clean LC (10-28); J2312 q check and Roche restarts, J0009 all sectors, WISE images of new EBs, J1122 FFI (fails) (10-28 morning); J2312 q profile 0.4–1.0, J1604 final eval, J2048/J1108 FFI light curves, J2048 PHOEBE (fails) (10-29); J2312 free q 0.602, J2048 dip phase-lock/centroid/eccentric refits, J1108 PHOEBE (fails) (10-30); J2312 Roche-radii SED (passes) and emcee chunk (q 0.594), J2048 dip on target (aperture test), J1108 hump on target and eccentric Roche fit (χ² 72,770 → 18,993) (10-31); J2312 emcee 16×15 (q 0.597), J1108 eccentric Roche χ² 6883 (e 0.29), J2048 eccentric Roche (fails) (11-01); J2312 per-sector timing and period correction (χ² 4982 → 4764), J1108 start 2 χ² 5693 (e 0.33), J0009 Class II YSO grading (11-02); J2312 emcee at the corrected period (q 0.596), timing re-check and linear-LD test, J1108 final fit (SED passes, light curve fails) (11-03); J2312 quadratic LD (χ² 4764 → 4622), J1108 l3 and q 1.3 tests (secondary still fails) (11-04); J2312 quadratic-LD timing and emcee (q 0.598), J1108 pinned-e test (fails; parked) (11-05); J2312 S16 time offset (χ² 4622 → 4539), combined candidate CSV and spreadsheet (11-06); tier A geometry, J2312 colour/PSF/archive checks (11-14); tier A W4 morphology, J2312 multi-scale and ridge figures, tier A nebula-modeled W4 (11-15); morphology columns in the candidate tables, J2218 FFI per-sector fit and timing (11-16); J2218 l3 test and refined plate timing (11-17); J2312 Gaia-T check, J2218 tertiary SED and LD scan (11-18); J0739 per-sector FFI fit at Gaia T and emcee (11-22 to 11-24); J1419 per-eclipse baselines (11-25), period correction (11-26) and cubic-baseline fit and emcee (11-27).

## Status at handoff

Latest daily cloud results: `docs/DAILY_LOG.md` and the "Cloud run" section of `docs/DD_EB_CROSSMATCH.md`. See **`docs/HANDOFF.md`** for the Mac-session status (PHOEBE round-1 results, round-2 runs in flight, exact next steps). It supersedes the status and open-task lists below.

## Open tasks (priority order)

1. Finish the PHOEBE runs. Run `summarize_phoebe.py`, add the results to `docs/DD_EB_CROSSMATCH.md` and `docs/J1122_EPHEMERIS_CORRECTION.md`, and list which candidates pass the blackbody and photometry checks.
2. ~~Join the Gaia `ECL` matches to I/358/veb.~~ Done: all 408 have a veb solution; periods agree for 96% of those with another survey period (`src/crossmatch/gaia_veb_join.py`).
3. Improve the WISE image S/N, for example with a plane-fit background in a 18–35″ annulus. Then re-run cutouts and visually review every tier-B object flagged `wise_image`.
4. Look for more EB surveys:
   - TESS-FFI EB catalogues newer than Prša+2022 (for example IJspeert+2024, Howard+2025);
   - OGLE Galactic-disk EBs;
   - Pan-STARRS1 3π variables;
   - Kepler/K2 EBs (Kruse);
   - recent ZTF EB catalogues.
5. Fit the remaining tier-A objects: J073937 (no TIC Teff, hot), J024542, J173224, J223553 (long period, shallow), J220912 (RUWE 43, caution).
6. Treat the top tier-B objects: YSOs as a separate primordial-disk class, single-survey EBs as needing TESS confirmation of eclipses.
7. For J1122: redo the custom-aperture extraction on all 7 sectors with the new ephemeris, and compare QLP vs custom eclipse depth (dilution).
