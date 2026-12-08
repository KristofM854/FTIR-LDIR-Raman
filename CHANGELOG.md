# Changelog

Format: [Keep a Changelog](https://keepachangelog.com/en/1.1.0/). Entries that
change results on existing data are marked **(results)**.

## [Unreleased]

### Added
- Reproducibility output folders carry the input data's folder after the
  time stamp, as the pipeline's run folders do (the last two folders the
  runs' input files share): `ldir_20261203_095015_test-data_PP` for PP/A-C.
  From pipeline runs, the input files the runs' manifests record.
- Viewer, Multi-Run tab: the hover table shows each run's identification
  quality (Raman HQI, FTIR AAU Quality, LDIR quality). The comparison message
  lists only instruments skipped or not compared, no longer the tool's
  "links skipped" counts.
- Viewer, Multi-Run tab: "New comparison from pipeline runs". Select the
  runs of one filter's replicates and press Compare: every instrument found in
  two or more of them is compared (`tools/reproducibility.R --runs` in a
  separate R process, `shiny_app/global.R: repro_from_runs()`), the results go
  to the reproducibility folder and the first is opened. No separate tool run
  for runs the pipeline already analysed. The tool takes `--out <folder>`.
- File chooser: a PNG that no other rule claims is taken as the LDIR image
  (only Clarity exports PNG; a Bruker PNG keeps its OPUS pairing), so it is
  no longer asked about. With two such PNGs the question stays.
- File chooser: a BMP over 100 MB is taken as the Raman image (the WITec
  mosaic), before its header is read.
- Viewer, Multi-Run tab: "Particles: Plastics / All particles" switch
  (default plastics) for the overlay, the per-run counts, the composition
  pies and the summary (the summary row of that scope). An output written
  before the scopes shows all particles, with a note.
- Reproducibility in two scopes (`R/reproducibility.R`: `REPRO_SCOPES`,
  `repro_scope_keep()`): "all" particles, and "plastics" -- the particles at
  least one run identified as a synthetic polymer (not semi-synthetic,
  natural or unknown) above the quality cutoff. The runs are matched on all
  particles first, and the scope only chooses which matched particles count
  (filtering before matching would split a particle called PP in one run and
  unknown in another). `reproducibility_summary.csv` has one row per scope
  (`scope` column), the plots are written for both
  (`repro_<plot>_plastics.png`), and the particle and point tables carry a
  `plastic` flag. PP A–C (LDIR): all particles 78, in all 3 runs 27 (35%);
  plastics 24, in all 3 runs 16 (67%).
- `tools/strip_ldir_sam.R`: strips a `.sam` from within R (runs
  `tools/strip_ldir_sam.py` with the pipeline's Python) and copies the
  stripped file into every run folder that shares the project file
  (replicates A, B, C of one filter; each run uses its own analysis).
  Settings at the top of the file. Test in `test-strip-ldir-sam.R`.
- `run_tests.R` runs only some test files: by name
  (`Rscript run_tests.R ldir-sam`) or `--changed[=<commit>]`, the tests of
  the files changed since HEAD (or the commit): the test files that name a
  changed source file, plus the `run-folder` smoke test; the full suite for a change to
  the core of the pipeline or the test setup; nothing for documentation.
  `--dry-run` lists them with the reason. `test-run-tests-select.R`.
- `tools/strip_ldir_sam.py`: strips a Clarity project file (`.sam`) to the
  particle records the pipeline reads (ID, outline, area, width, height),
  byte for byte, with the original's name and MD5 in a header line (dataset
  A: 171.8 MB -> 170 kB). Python standard library only.
  `test-strip-ldir-sam.R` checks that the reader gets identical records from
  the original and the stripped file (synthetic project file; dataset A's
  file stripped again).
- `tools/quality_sensitivity.R`: reruns matching, agreement scoring and
  detection rates of a finished run with one instrument's quality cutoff
  shifted at a time (±0.05 on the 0-1 scales, Raman ±5 HQI), alignment and
  distance gates fixed; writes `07_diagnostics/quality_sensitivity.csv`.
  The default run is unchanged. Method and dataset A results in
  `docs/validation.md` (section 9), after Morera-Gómez et al. (2025),
  doi:10.1016/j.apr.2025.102715.
- Size agreement between instruments (`R/size_agreement.R`, called from
  `run_pipeline()`): on the primary pairs of every matched table, Bland-Altman
  on the log size ratio (geometric mean ratio with 95% CI, 95% limits of
  agreement as ratios), proportional bias (slope of the log ratio on the mean
  of the logs) and Lin's concordance correlation coefficient on log sizes with
  a bootstrap 95% CI (2000 resamples, fixed seed), for Feret max and, where
  both instruments report an area, the circle-equivalent diameter; overall
  and per size class. Written to `07_diagnostics/size_agreement.csv` with the
  matching size limit (the limits of agreement are truncated by it); one
  Bland-Altman plot per pair in `07_diagnostics/plots/`, `all_diagnostics.pdf`
  and the report. Method in `docs/validation.md` (section 8); tests in
  `test-size-agreement.R`; the dataset A fingerprint gains the size
  agreement rows (all earlier values unchanged).

### Changed
- The LDIR thin-plate-spline refinement is off by default
  (`ldir_tps_refine = FALSE`): every instrument is now aligned by one
  similarity transform. The spline stays available as an option. It is fitted
  to the pairs it then re-matches and is kept whenever the pair count rises,
  which on a dense field can add chance pairs. Dataset A is unchanged (32 LDIR
  pairs with or without it).
- Run folders carry the sample name after the date and the day's run number:
  `output/YYYY-MM-DD_N_<sample>` (`make_run_dir()`). The name is
  `config$sample_id`; `main.R` asks for it once after the files are confirmed,
  pre-filled with the last two folders the input tables share
  (`default_sample_name()`: `.../PET/A` -> `PET_A`), and a preset `sample_id`
  skips the question (read once, like `input_mode`). Without one,
  `run_pipeline()` takes the folder default and writes it to the particle
  tables' `sample_id`. Folder names keep letters, digits, `-` and `_`, at most
  40 characters (`run_name_slug()`).
- **(results)** LDIR positions come from the Clarity project file alone when
  it fits the table (`place_ldir_by_sam()`, `R/ldir_sam.R`): each row at its
  own outline, with the pixel size the file's own areas give (dataset A:
  5.000 µm/px for all 40 particles); the LDIR image only gives the frame and
  the backdrop. No analysed image and no Python are needed. Before, the `.sam`
  was read only with the analysed image and picked its blobs, whose
  Excel-area calibration (4.816 µm/px) left a 3.8% scale for the alignment to
  absorb: LDIR → Raman scale now 1.0000 (was 1.0381), landmarks 19, FTIR
  (Bruker)–LDIR 19 pairs (was 18). Without a fitting `.sam` the image path is
  unchanged. New image provenance "sam".
- **(results)** Dataset A includes the particle records of its LDIR Clarity
  project file (`examples/dataset_A/LDIR_data.sam`, 170 kB, stripped from
  171.8 MB): the LDIR join is exact (40 of 40 rows by their own outline, median
  outline-to-particle distance 0.0 px). The size/shape join had 33 of 40 rows
  right; `LDIR_coord_swaps.csv` corrected 7 of them but exchanged 9 the join
  had right (31 of 40) and is removed from the dataset. LDIR–Raman 32 pairs (was 31), FTIR (Bruker)–LDIR 18 (was 17); LDIR →
  Raman scale 1.0381, −178.46°; LDIR size agreement tightens (LDIR / Raman 95%
  limits of agreement 0.80–1.38, CCC 0.97); LDIR agreement at a 0.80 cutoff is
  100% (the earlier 94–97% were exchanged rows). Only LDIR values of the
  regression fingerprint change.
- **(results)** LDIR's "area covered" (detection rates, partner status, the
  viewer's Match Details) is its scan circle (`ldir_scan_diameter_um`, about
  the image origin, the scan centre) clipped to its image, not the whole image
  rectangle: in an image showing the full scan field, a particle of another
  instrument in a corner outside the circle was counted as an LDIR miss
  ("not_found") and is now "outside_area". Dataset A unchanged (its 4.8 mm
  overlay lies inside the 13 mm circle).
- **(results)** Detection rates and partner status: "outside the area" of an
  instrument is now its image (`00_manifest/images.json`), mapped into the
  shared frame with that instrument's transform (`coverage_areas()`,
  `R/detection_rates.R`), not the convex hull of its particles, which on a
  sparse filter is much smaller than the scan and dropped real misses from the
  rates (dataset A: LDIR A19 was "outside_area" against Raman, now
  "not_found"). The hull is used when an instrument has no image or an image
  placed from the particle extent (`particle_extent_approx`), and the log says
  so. New column `found_by_area` ("image" / "hull") in
  `07_diagnostics/detection_rates.csv`. The areas are written to
  `07_diagnostics/coverage_areas.csv`, and the viewer's Match Details uses
  them too: "Outside the area this instrument scanned (its image)", or, for an
  instrument without an image or a run without the file, "Outside the area of
  this instrument's particles (no image of its scan)".
- Viewer Match Details: "at this spot" uses the pipeline's gate for the
  partner status and detection rates, max(pair gate, 0.15 × the particle's
  major axis). The viewer had also widened it to 0.5 × the larger of the two
  particles' lengths and used the Feret max when there was no major axis
  (dataset A: LDIR A19 searched 65 µm against Raman, the pipeline 21.2 µm);
  on dataset A, 73 of 158 unmatched particle/instrument lookups differed from
  `05_matches/partner_status.csv` in status or radius, now none. The "chance of an
  unrelated particle this close" is the pipeline's own estimate
  (`chance_partner_rate()`, sourced by the viewer instead of a copy of the
  formula): the same `p_chance` as `partner_status.csv`. Matching unchanged; dataset A
  fingerprint updated for the detection-rate and partner-status values only.
- **(results)** Dataset A uses the Bruker Lumos image
  (`examples/dataset_A/FTIR_bruker_image.png`, placed from its OPUS values in
  `FTIR_bruker_image.txt`; the map origin from the OPUS measurement-area
  annotation): `run_example_A.R` and `validate_example_A.R` load it, and the
  Bruker table is fitted to the image (close to identity). FTIR (Bruker) →
  Raman +1.61°, scale 1.0020 (was +1.62°, 1.0021), the same 20 / 17 / 17
  Bruker pairs with distances changed by ≤ 1.5 µm; the Bruker–PerkinElmer
  positional error is now fitted (14.4 µm), so those pairs have `p_true`.
  Only FTIR (Bruker) values of the regression fingerprint change. The
  one-dialog input recognises a Bruker image in any format by the OPUS
  placement `.txt` of the same name next to it (or a name matching the Bruker
  table), not only as a 32-bit BMP.
- Roadmap "PET vs PC": the PerkinElmer PET calls on the polycarbonate
  reference filter are the instrument's own labels ("PET", library spectrum
  "PET6"), not a misclassification by the family map; the map is unchanged.
  Tests pin the PerkinElmer "PET"/"Polycarbonate" labels and plain
  "Polyester" -> PET (`test-material-families.R`).

### Fixed
- Multi-Run tab: the quality slider started at the lowest quality in the
  data, so it showed every particle while the single-instrument tabs start at
  their cutoff. It now uses the single tabs' scale and default (FTIR 0.7,
  Raman HQI 70, LDIR 0.85).
- Multi-Run tab, LDIR: the background was never placed from the LDIR image's
  calibration, so an image turned against the `.sam` was not turned back
  either. `tools/reproducibility.R` stored run 1's placement with `<<-`
  (a global variable, not the run), so `reproducibility_meta.csv` had no
  `ldir_*` columns and the viewer fitted the image to the particle extent.
  Fixed; `--runs` mode now takes the placement (and the turn) from each
  run's manifest.
- Viewer, Summary tab without a run (or without `partner_status.csv`): the
  partner-status menu errored ("attempt to set an attribute on NULL"), and
  plotly still warned that the click source was not registered (the
  `suppressWarnings` of the earlier fix does not reach it: plotly warns after
  the call). The clicks are now read only once the plot has been drawn.
- `tools/reproducibility.R` read LDIR replicates without their `.sam`: the
  Excel + image path always analysed the image and joined the rows by size
  and shape, even with the Clarity project file next to the Excel (PP A–C:
  all 145 rows joined, none from the `.sam`). It now places the rows from the
  `.sam` as the pipeline does (`ldir_place_from_sam()`), with the image's
  turn recorded in `reproducibility_meta.csv` and turned back in the
  Multi-Run tab; without a `.sam` (or with two) the image is analysed as
  before.
- LDIR image turned against the `.sam`: an exported LDIR image can be turned
  by a quarter turn (or mirrored) against the scan the `.sam` describes (PP A
  field sample: a quarter turn counter-clockwise; all 15 identified
  particles within 6 µm of the image's particles once turned, none within
  100 µm as placed). The native LDIR view then showed the particles off the
  image, and the "auto" rotation turned the image a second time.
  `place_ldir_by_sam()` now measures the turn (of the 8 turns and mirrors,
  the one with the image brightest at the outline centroids, clearly ahead
  of all others; else taken as not turned, with a warning), logs it, and
  records it in the manifest (`ldir_circle$image_turn_deg`, `image_flip_y`);
  the viewer turns the image back (`turn_ldir_raster()`). The positions,
  alignment and matching do not use the image and are unchanged; dataset A
  fingerprint unchanged (image not turned). Test: dataset A's image turned
  and mirrored all 7 ways.
- `main.R`: the input questions (which instrument made a table or an image,
  which file of several, the instruments of the run) open in a window sized
  to the question, which wraps above the list. The Windows `select.list()`
  box showed the question in its title bar and cut it after a few words, so
  it could be read in full only in the R console. `select.list()` remains
  the fallback without Tk.
- **(results)** Material families: names with a polycarbonate term and
  "polyester" ("Polyester carbonate", "Poly(ester carbonate)", "Polycarbonate
  polyester", PET/PC blends) were PET through the generic polyester rule; PC
  terms now win (shared `.pc_terms` in `R/08b_material_map.R`, also accepting
  "Poly carbonate"). Plain polyester, filled polyester ("calcium carbonate
  filled"), PET, PETG, PBT and the terephthalates are unchanged.
- **(results)** Material families: "Epoxy polyester" and "Epoxy-polyester"
  were PET (only "Epoxypolyester" in one word was excluded from the generic
  polyester rule); every spacing and both word orders ("Polyester epoxy
  hybrid") now go to Epoxy (`.epoxy_polyester`).
- **(results)** Material family audit (`R/08b_material_map.R`): rule order no
  longer moves a polymer into another family.
  - Urethanes are PU whatever their polyol: "Polyester urethane",
    "Polyester-based polyurethane" (were PET), "Polycarbonate polyurethane"
    (PC), "Polyether urethane" (Other polymer).
  - German library names are read as English (`.german_polymer_words`):
    "Polyamid", "Polystyrol", "Polycarbonat", ... were Other polymer (a
    Disagree against the English name), "Polypropylenglykol" was PP.
  - Polyamide anywhere in the name: "Glass fibre reinforced polyamide" was
    Mineral; "PA-6" and "Polyphthalamide" are PA. A glass-filled or
    reinforced compound is no longer Mineral.
  - Chlorosulfonated polyethylene (CSM, Hypalon) is Rubber (was PE when the
    modifier came first, Other polymer otherwise).
  - "PAN" is Acrylate like "Polyacrylonitrile" (was Other polymer, so the
    two never agreed); "Acrylic fibre", "Modacrylic" are Acrylate.
  - "PET-G" and "Glycol-modified PET" are PET / PETG; "Epoxide resin" Epoxy.
  - The polyester and PC exclusions see every "|" part of a name and every
    synonym of a library entry ("TRADE X | POLYESTER | POLYURETHANE" was PET).
- **(results)** Chlorinated PE is PE family in every spelling: LDIR's
  "Polyethylene (chlorinated)" was Other polymer (against PE: Disagree, now
  Family); "CPE" was Unknown. All spellings are the exact polymer CPE.
- **(results)** PBAT is its own exact polymer (family Other polymer):
  "Polybutylene adipate terephthalate" was PET.
- **(results)** New family "Mixed" (category Synthetic): blends of two material
  families ("Polyethylene/polypropylene blend", "PE/PP", was PP) and LDIR's
  lumped class "Acrylates/Polyurethane/Varnish" (was PU). A pair with a Mixed
  side is Unresolved, Exact only against the same name; the name is kept as
  the exact polymer. Copolymers and filled or pigmented plastics are unchanged.

### Removed
- Manual LDIR coordinate swaps: `config$ldir_coord_swaps`,
  `ldir_coord_swaps_suffix`, `ldir_coord_swaps_path`, the `*coord*swap*.csv`
  sidecar and its recognition in the one-dialog input, and
  `apply_ldir_coord_swaps()` / `load_ldir_coord_swaps()` /
  `find_ldir_coord_swaps_file()`. The Clarity project file (`.sam`) places
  every LDIR row exactly; on dataset A the manual file had exchanged 9 rows the
  size join had right. Without a `.sam` the size/shape join is used as it is.

## [1.0.0] — first archived release

Pre-release audit and portability refactor (branch `audit/pre-release`).

### Fixed (audit, branch `audit/fable-fixes`; see AUDIT.md)
- M-01: `detection_rates()` no longer stops ("missing value where TRUE/FALSE
  needed") when `min_particle_size_um` is below 20 and a particle is smaller
  than the first size class; such particles count in "all sizes" only.
- M-02: a run in which every particle of one instrument is below its quality
  cutoff (or no particle is left to match) no longer stops in the matcher
  ("no points in query!"); the pair is written with 0 matches.
- M-03: the viewer and the report classify LDIR-Raman pairs with the gate the
  run used (`07_diagnostics/chance_pairs.csv`) instead of the configured
  20 um; a run whose fitted gate was wider no longer loses pairs in the
  overlay, particle groups and concordance tables, and the overlay summary
  names the right gate.
- M-04: the Summary tab's and the report's alignment check shows the fitted
  positional error also for runs whose reference is an FTIR (it was "-").
- M-05: `00_manifest/supporting_files.csv` records the MD5 of every side file
  the run used (LDIR coordinate swaps, analyzed image, .sam, placement files),
  like the input files in the manifest.
- L-01: `writexl` declared in `Suggests`: the two Excel tests of the
  column-mapping reader need it and were skipped wherever only the declared
  packages are installed (the CI workflow).
- M-06: `07_diagnostics/plots/all_diagnostics.pdf` is written with
  `cairo_pdf` (as the report), so dashes and "µ" in plot titles are no longer
  replaced by dots outside a UTF-8 locale; the device is closed when a plot
  fails.
- L-02: README: the viewer's tab list (FTIR (Bruker), Summary, Run Info,
  Multi-Run), the output table (`alignment_summary.csv`, `partner_status.csv`,
  `supporting_files.csv`, `ldir_outlines.csv`, `debug/`) and the module list
  follow the current code.
- L-03: config comments and README say what the code does for the LDIR gate
  (20 um only against the reference without a fit; 50 um for LDIR with another
  aligned instrument) and for mirrored poses (FTIR: never; LDIR: excluded in
  Tier 2 only).
- **(results)** H-01: a bracketed qualifier is no longer dropped from the
  exact-polymer name, and an Exact agreement needs the two families to agree.
  LDIR "Polyamide (naturally occurring)" against PA was scored Exact and is
  now Disagree (as the README describes); "Polyethylene (chlorinated)" against
  PE likewise. Abbreviations in brackets ("Polycarbonate (PC)") are unified as
  before. Dataset A: unchanged (all scored pairs are PET).
- **(results)** H-02: the LDIR alignment gets the chance test of the FTIR
  alignments. A Tier 2 LDIR pose (landmarks not accepted) counts as determined
  only when its anchor pairs exceed what the pose search finds by chance
  (`align_determined_p`); otherwise the LDIR pairs are written but not scored,
  LDIR is paired with no other instrument, and no triplets are built.
  `alignment_summary.csv` records that test's p (it held the p of the rejected
  landmark attempt, with `determined = TRUE`). Dataset A: unchanged (landmarks).
- **(results)** H-03: pair confidence `p_true` takes the share of true pairs
  from the reference density instead of the fitted mixing weight, which
  counted distant true pairs of large particles as chance. Dataset A: expected
  wrong pairs 1.4 / 3.0 / 1.0 -> 0.25 / 0.35 / 0.05 (chance estimate 0.6 / 0.5
  / 0.1); pairs with p_true >= 0.9: 29 / 14 / 26 -> 30 / 16 / 28;
  chance-corrected identified rate FTIR (Bruker) -> Raman 62.4% -> 73.6% (raw
  75.0%). The fitted sigma, the gates and the pairs are unchanged.
- M-11 (documentation): README states that the LDIR join without a `.sam`
  file is not exact, what the join check cannot see, and that the example
  dataset needs its manual corrections.
- **(results)** M-12: **extent rule for large particles.** Two particles of
  similar size (Feret max within 2x) also pair when one centre lies within the
  other's extent (distance <= 0.5 x the larger major axis), and a particle
  without a partner that lies on an already paired particle becomes an
  *additional* pair of it (several particles of one instrument on one of
  another; both stay separate rows). Both only where an unrelated particle of
  comparable size within that radius is unlikely (<= 20%), so not on dense
  fields. New columns `pair_type` and `match_rule` in the match tables; new
  config `match_extent_factor` (0 = off), `match_extent_max_size_ratio`,
  `match_extent_max_chance`. Agreement and triplets use the primary pairs.
  Additional pairs need a chance <= 5% (`match_additional_max_chance`): at 20%
  the synthetic run with known pairs gained a wrong one. The viewer keeps one
  row per particle. Extent pairs are left out of the TPS distortion check and
  the LDIR TPS control points. Dataset A: pairs with Raman 31 / 18 / 28 ->
  33 / 20 / 31 (FTIR PerkinElmer, FTIR Bruker, LDIR; no additional pair at
  the 5% limit), triplets 28 -> 31,
  FTIR (Bruker) with FTIR (PerkinElmer) 16 -> 17, with LDIR 14 -> 17; detection
  of particles > 200 um by Raman 85% / 70% -> 100% / 100% (FTIR PerkinElmer /
  LDIR particles). Regression fingerprint regenerated.
- M-08: partner status `partner_not_matchable`: the other instrument has a
  particle there that passes its quality cutoff but is in no pair (below the
  size limit, or the sizes differ by more than `match_max_size_ratio`). Such
  rows were labelled `paired_elsewhere`. Own colour in the viewer and report.
- **(results)** M-09: native cellulose ("Cellulose", LDIR "Cellulosic", cotton)
  is the natural family Cellulose and no longer counts as a plastic; rayon,
  viscose, lyocell, cellulose acetate and other derivatives are the
  semi-synthetic family "Regenerated cellulose". LDIR "Polyamide (naturally
  occurring)" is Protein (was Natural): it agrees with wool / silk / protein
  and disagrees with PA. Changes the "plastics" counts and rates of field
  samples; dataset A is unchanged.
- M-15: `opus_ftir_bruker_image` defaults to `NULL`; the values of the field
  sample it was pre-filled with are kept as a commented example. A Bruker
  image is registered on its particles unless the run sets its own OPUS
  values.
- M-14: `00_manifest/session_info.txt` records the versions of Python, numpy,
  scipy and Pillow when the run used the Python detector.
- M-07: a mirrored LDIR pose is accepted and flagged: the run logs a WARN
  (the alignment check already showed "Mirrored: yes").
- M-11: a run that joins the LDIR table without a `.sam` file logs a WARN
  saying that the join is not exact and what to check.
- M-10: `pose_p` (`alignment_summary.csv`, Summary tab, report) is one
  quantity for every alignment tier: the chance p corrected for the pose
  search. Landmark poses reported the uncorrected p (dataset A: 2.9e-25 ->
  1.8e-19 for FTIR PerkinElmer). Which poses are accepted is unchanged. The
  viewer's verdict follows the pipeline's `determined`.
- M-13: the overlay summary counts unmatched particles like the run log:
  only particles above their quality cutoff and the minimum size.
- L-04: viewer: the always-empty `uploaded_data` state left from the removed
  Upload Data tab is gone (cache keys, report captions, file names).
- L-05: `transform_params_ldir_<ref>.txt` holds the full transform: the LDIR
  normalisation (centroid, pre-rotation, y flip, scale), the reference
  centroid, the 3x3 matrix and whether a TPS refinement was applied.
  `alignment_summary.csv` names the LDIR method like the FTIR ones
  ("landmark", "ransac").
- L-09: `manifest.json` no longer records the user name; the run's own images
  are recorded relative to the run folder (a run folder can be moved and still
  opens in the viewer) and input files under the working directory relative to
  it. A file picked from elsewhere keeps its full path.
- M-16: the dataset A regression fingerprint also covers pair confidence,
  chance pairs / gate / sigma, detection rates, partner-status counts, the
  alignment verdict and pose p, and the LDIR join positions (918 values, was
  183). A change to any of these now needs a deliberate fingerprint update.
- L-06: tests that cut a block out of `main.R`, `app.R`, `global.R` or
  `tools/reproducibility.R` by its marker lines fail when the block is not
  found, instead of skipping.
- L-07: the built-in readers look a column up by the start of its name before
  falling back to any substring ("Area" no longer depends on coming before
  "Convex Area" in the export).
- L-08: a particle without a size is in the base of the detection rates and
  the partner status, as it is in the matching ("all sizes" only).
- L-11: log labels: the matcher names the instruments ("FTIR (Bruker) ->
  Raman", was "ftir -> raman" for both FTIR types); landmark lines name the
  actual reference; the viewer no longer says "WITec extent" for an
  auto-calibrated Raman image; the BOM in the coordinate-swap reader is
  matched by its bytes (ASCII source, any locale).
- Viewer, overlay **Match Details**: the table is filled from all particles of
  every instrument, whatever the viewer filters (the hover still picks only
  drawn particles). An instrument without a pipeline partner shows the
  particle it has at that spot, with the reason it was not matched (below its
  quality cutoff, below the size limit, paired with another particle), the
  distance and the chance of an unrelated particle that close, or "Nothing
  found within ... um" / "Outside the area this instrument scanned". It no
  longer depends on `partner_status.csv` (which a run may lack and which
  covers only instruments ticked in the overlay), so the Note row is no longer
  empty where an instrument found a particle below its cutoff.

### Added
- Summary tab: **size agreement** in part 3 (from
  `07_diagnostics/size_agreement.csv`): per pair the geometric mean ratio,
  95% limits of agreement, proportional bias and Lin's CCC, for Feret max or
  the circle-equivalent diameter; the Bland-Altman plot of a chosen pair; the
  same by size class behind a toggle. The table is the report's
  (`size_agreement_table()`); CCC intervals now read "a to b".
- `opus_ftir_bruker_image` defaults again to the Faanui SW1L R4 A values
  (M-15 had made it `NULL`). Order: a side file next to the Lumos image wins
  over the default, values set for a run (`config_overrides`) win over the
  side file (`choose_opus_values()`). The run log warns when the default
  values are used; values that do not fit the image are ignored as before.
- **Summary tab, easier to read and more complete** (report pages follow):
  - Alignment check: a verdict per instrument first ("fixed by the data",
    "check", "NOT DETERMINED"), the orientation in words (nearest quarter turn
    and the deviation from it), the scale flagged outside 0.97-1.03, and small
    panels of each instrument's particles over the reference's; the full table
    behind "Details".
  - Part 2's scope switch moved into part 2 (it never applied to parts 1 and
    3); the plastics table folded into the material chart ("Show as a table");
    instruments in one order everywhere.
  - Sizes: all instruments on one axis (log scale) with medians, a median
    table with 95% intervals; size statistics with each instrument's quality
    cutoff and the IQR instead of the standard deviation. This also brings the
    FTIR (Bruker) sizes, which had no histogram.
  - Pair matrix: identified and detected in one cell, with a one-line reading
    guide; matching quality behind "Details", with family agreement now also
    for pairs without Raman (from the match files).
  - Why particles are not matched: per instrument, shares and counts on the
    bars; clicking a segment opens the Overlay with those particles
    highlighted and every material shown.
  - Particle groups: UpSet-style dots for the instruments of each bar, bars
    split by polymer family.
  - Material concordance: one line per pair (same family, most common
    disagreement) above the detailed table.
  - Detection rates by size: legend in words ("Of Raman's particles: found by
    LDIR") and the particle counts under each size class.
- **OPUS side file for the Bruker Lumos image.** The scan's OPUS values in a
  `.txt` next to the image (`<image name>.txt`, template
  `inst/templates/opus_placement.txt`, names as in the OPUS report) place the
  image exactly; `read_opus_placement()`, `find_opus_placement()`, config
  `ftir_bruker_opus_path`. Used when `opus_ftir_bruker_image` is not set, so
  every scan carries its own calibration now that the config no longer has a
  sample's values as default (M-15): without them the Lumos image of the
  Faanui sample fell back to an approximate placement and its alignment to
  1 pair. The one-dialog input recognises the file; Run Info lists it.
- **One dialog for all input files** (`main.R` default `input_mode <- "all"`).
  Select every file of a sample at once; each is recognised by its content
  (`classify_input_file()`, `assign_input_roles()` in `R/00b_file_input.R`):
  table columns, Excel sheets, BMP headers (Lumos 32-bit; WITec mosaics
  without a resolution field), the analyzed LDIR image's few colours, the
  `.sam` signature, the WITec and FTIR placement `.txt`, the coordinate-swap
  header. The file name decides only where the content cannot (which FTIR
  table is PerkinElmer or Bruker, when no paired image tells), and a question
  is asked where neither does or when one role has two candidates (two Raman
  tables, two `.sam` files). The confirmation lists every file with its role
  and the reason. On the Faanui field sample 10 of its 12 files are assigned
  without a question; the remaining question is which of its two Raman tables
  to use. The per-slot dialogs remain as `input_mode <- "explicit"`.
  A segmented PerkinElmer scan in a subfolder of the selected files' folder
  (the dialog selects one folder's files) is found and joins the selection
  (`find_segment_scans()`); with a single PerkinElmer table also selected, or
  several scans, the operator chooses which to use.
  `main.R` reads `input_mode` once and removes it, so a value left in the R
  session by an earlier run (the old `main.R` set `input_mode <- "explicit"`
  itself) no longer chooses the next run's mode.
- Config `ldir_processed_image_path` and `ldir_coord_swaps_path`: the analyzed
  image and the coordinate-swap CSV by path, whatever their names (the
  one-dialog input sets them; otherwise they are found by name as before).
- **Library comparison in the multi-run tool** (`tools/reproducibility.R`,
  Multi-Run tab): tables of one scan identified against different spectral
  libraries are linked by particle ID (detected from equal IDs at equal
  positions; replicates are linked by position as before). New: concordance
  at exact-polymer level besides family; both over the particles every run
  identified above the quality cutoff, with the number identified below it in
  some run; `reproducibility_crosstab.csv` (family of run 1 against each other
  run, with how many both identified above the cutoff); runs named after their
  files (`run<i>_label` in `reproducibility_meta.csv`); per-run quality and
  cutoff state in `reproducibility_particles.csv` / `_points.csv`.
- **Run Info: supporting files.** A table of the side files the pipeline looks
  for next to each instrument's data (FTIR scan segments and placement .txt,
  Bruker placement / OPUS values, Raman WITec placement .txt, LDIR analyzed
  image, .sam project file, coordinate swaps): how to name them, whether this
  run found them, and what they do (or the fallback without them). Runs record
  the ones they used in `00_manifest/supporting_files.csv`.
- Overlay: the four instrument filter cards are one height, with a fixed-height
  material list, so their controls line up whether or not a list scrolls; the
  ID-pattern box and its Apply button sit on one line (also on the instrument
  tabs).
- **Viewer reorganised around one question per tab.** The instrument tabs show
  what each instrument found; the Overlay and the Summary tab show how the
  instruments agree.
  - Instrument tabs: match status removed (Match Status boxes, "Show all
    detected", pair-confidence colouring, LDIR match-score slider, "Show Raman
    partners", "Hide unmatched"). Its "matched" meant matched to Raman (to FTIR
    PerkinElmer on the Raman tab) and so differed from tab to tab. Points are
    now filled above the instrument's quality cutoff and open below it; the
    hover table says which.
  - Summary tab, in three parts: (1) **alignment check** per instrument
    (method, scale, rotation, mirror, residual, positional error, pose by
    chance, verdict; new pipeline output `04_alignment/alignment_summary.csv`);
    (2) what each instrument found (as before; size statistics now count
    particles above / below the quality cutoff instead of matched / unmatched);
    (3) how the instruments agree: **pair matrix** (identified / detected, each
    direction, with 95% intervals), matching quality per pair, **why particles
    are not matched** (from `partner_status.csv`), **particle groups** (which
    combinations of instruments found the same particle, as in the overlay's
    symbol view) and **material concordance** per instrument pair; then the
    detection rates by size.
  - Report: the same alignment and agreement pages, the concordance tables as
    an appendix.
  - Removed: the Upload Data tab (loaded the old CSV bundle from before run
    folders) and the overlay's "Multi-instrument (3+/4)" option (the symbol
    view's combinations show it).
- **Partner status, independent of quality** (`05_matches/partner_status.csv`,
  `partner_status()` in `R/detection_rates.R`): for every particle and every
  other instrument, what that instrument has at its position whatever the
  quality: matched, partner below its quality cutoff, this particle below
  its cutoff, both below, partner paired elsewhere, nothing found, or outside
  the partner's area; with the partner's ID, material, quality, distance and
  the chance of an unrelated particle within the gate. Matching itself is
  unchanged (quality-passing particles only). The run log counts the statuses
  per pair. In the viewer's overlay, the "Match Details" table fills an
  instrument with no match from this file (in italics, with a note such as
  "below the HQI cutoff: not confidently identified" and the distance), and
  unmatched particles get a ring coloured by status in both views
  (checkbox, on by default).
- **Any combination of two to four instruments**: the shared frame is Raman
  when present, else FTIR (PerkinElmer), else FTIR (Bruker); every other
  instrument is aligned into it and every pair is matched. Output files keep
  their names and columns (`matched_<a>_<b>.csv`; new: `matched_ldir_ftir_bruker.csv`).
  `04_alignment/aligned_<instrument>.csv` holds every instrument in the shared
  frame; the viewer and the report show any combination. The file picker
  requires no particular instrument, only two data files.
- **Data contract**: every reader returns one canonical particle table
  (`R/particle_contract.R`), checked by `validate_particles()`; images are
  placed by one pixel ↔ µm mapping, recorded per run in
  `00_manifest/images.json`.
- **Column-mapping reader**: any particle table (CSV/Excel), with units,
  y orientation and decimal commas, via `config$<role>_column_map` (R list or
  JSON). An LDIR table with coordinates needs no image.
- **Per-instrument material tables** `inst/materials/<role>.csv` to translate
  instrument labels without editing code; `tools/material_vocabulary.R`.
- **`run_pipeline(config)`** and `load_pipeline()`: the whole run as a function
  of its config, without file dialogs; `config_overrides` when sourcing
  `main.R`.
- **WITec Raman image placement file** (`<image>.txt`) used automatically;
  large Raman images are downsized for the run and originals over 100 MB are
  no longer copied into every run.
- **LDIR join check** in every run (log line, `07_diagnostics/ldir_join_check.csv`).
- **Validation tools** (`tools/validation.R`, `examples/validate_example_A.R`):
  chance matches, gate and alignment sensitivity; `docs/validation.md`.
- **Example dataset A** (one filter, all four instruments) with a regression
  test, a synthetic end-to-end test with known transforms, a determinism
  test, and tests for the Python detector.
- Provenance: full parameter dump, R session and package versions, git commit
  (also outside a git checkout), input MD5s.
- `docs/input_format.md`, `docs/validation.md`, `docs/ai_assistance.md`,
  `CITATION.cff`, `.zenodo.json`, this changelog.

### Changed
- **(results) Field-sample quality control** (dense Raman fields: 12 000+
  particles put a chance partner within 150 um of every LDIR particle):
  - only particles passing their instrument's quality cutoff are matched
    (`match_quality_filter`; the agreement cutoffs);
  - distance gate 50 um (was 100); for LDIR see below;
  - Tier 2 alignment anchors are the quality-passing plastics
    (`align_anchor_plastics`);
  - landmarks are trusted also when their pairs are far above chance
    (Poisson p < 1e-8, `landmark_significance_p`), not only at >= 50% inliers;
  - RANSAC and global registration search scales 0.8-1.25 only (the span
    ratio was read as a scale: up to 3.8 for an FTIR scan of part of a
    filter, giving wrong poses and most of a field-sample run's time);
  - every run logs the expected share of chance pairs per instrument pair
    (`07_diagnostics/chance_pairs.csv`);
  - only particles >= 20 um (Feret max) are matched (`min_particle_size_um`,
    was 0) and a pair whose sizes differ more than 5x is not made
    (`match_max_size_ratio`). Dataset A: pairs 31/20/30 -> 31/18/29, Bruker
    with PerkinElmer 17 -> 16, with LDIR 19 -> 18; the five lost pairs are a
    Bruker particle sized 18 um (110-120 um on the other three) and two
    Raman particles sized 6-7 um next to a 23 um and a 318 um particle.
  Dataset A: transforms unchanged; pairs 32/29/34 -> 31/20/30 (FTIR PE,
  FTIR Bruker, LDIR with Raman), scored pairs 32/21/31 -> 31/20/30, 100%
  agreement; chance share 2-5%.
- Landmarks need 5 one-to-one pairs and the chance test (p < 1e-8);
  the share of landmarks that pair (>= 50%) no longer suffices on its own: 5
  of 6 random landmarks on a dense reference pair (p = 0.02). An interim
  minimum of 8 pairs rejected 7 pairs at p = 2e-13 on a reference filter.
- **(results)** LDIR gate 20 um (was 250): ~3 sigma of the LDIR positional
  error, which every run now fits and logs (sigma 7.1 um dataset A, 7.3 um
  field sample A; `position_error_window_um`, `chance_pairs.csv`, report).
  On field sample A the 75 um gate gave ~41% wrong pairs, 20 um ~5%. Pairs of
  two aligned instruments take the wider gate (50 um). Dataset A: LDIR-Raman
  29 -> 28, FTIR (Bruker)-LDIR 18 -> 14, triplets 29 -> 28.
- **Pair confidence** `p_true` on every matched pair (matched and agreement
  files): the probability that the pair is the true partner and not a chance
  neighbour, from the positional-error fit (larger particles: sigma at least
  0.05 x major axis). Agreement is also reported over pairs with p_true >= 0.9
  (`pair_confidence_high`). The viewer can colour matched particles by it.
  Synthetic field sample: expected wrong pairs 2.5, actual 2.
- **95% intervals** (Wilson) on every agreement rate: log, match_statistics,
  report.
- **Detection rates by size** (`07_diagnostics/detection_rates.csv`, two
  report pages, a Summary-tab plot): for every instrument pair, both ways, the
  share of one instrument's particles (quality-passing, >= 20 um, inside the
  other's covered area) that the other also found, per size class 20-50,
  50-100, 100-200, > 200 um, all particles and plastics, with 95% intervals
  and a chance-corrected rate (sum of p_true).
- Test: synthetic dense field sample end to end (`test-pipeline-field.R`).
- **(results on field samples)** The LDIR gate is set per run: 3 x the
  positional error fitted to that alignment, within 10-50 um
  (`match_gate_from_sigma`, `match_gate_sigma_k`, `match_gate_min_um`,
  `match_gate_max_um`); the fixed 20 um when there is no fit. With the
  analysed LDIR image sigma is ~3 um (field sample A), so the gate is 10 um and
  the chance pairs drop to about a quarter. Dataset A unchanged (21.2 um).
- **(results on field samples)** LDIR analysed image: the scale stays the scan
  diameter's unless the Excel areas imply one more than 1.5x off
  (`ldir_processed_scale_tolerance`; the overlay then covers part of the scan,
  dataset A 2.7x). The area estimate was 13% off on field sample A, where the
  alignment had to correct it. A difference above 5% is a WARN.
- Detection rates in two senses: *identified* (paired with a particle passing
  the other's quality cutoff, as before) and *detected* (any particle of the
  other instrument within the pair's gate, of any quality, with its
  chance-corrected rate); in `detection_rates.csv`, the report (four pages)
  and the Summary plot.
- Segmented PerkinElmer exports (temporary, `R/ftir_segments.R`): when the
  selected FTIR table is one of six segments, the run stitches the tables and
  images (2 x 3 grid column by column, 2 um/px) into `inputs/ftir_stitched/`
  and continues with them; `tools/stitch_ftir_segments.R` does it on its own.
  Checked on field sample A (15 plastics land on particles of the stitched
  image). The stitched table numbers its particles P_1 .. P_n (the export labels
  every non-plastic MP_-1, so its identifiers repeat) and keeps the exported
  identifier and the segment in `Identifier (export)` and `Segment`. A single
  PerkinElmer export with repeated identifiers is renumbered the same way on
  reading (`particle_id` P_1 .. P_n, the original in `identifier_export`).
  It writes the image placement next to the
  image (`<image>.txt`), which the pipeline reads for PerkinElmer and Bruker
  images when the config sets no extent.
- Viewer: hovering (and clicking) on the overlay finds only the particles the
  overlay draws -- its material, quality and size filters -- not every particle
  of the run, and a hovered particle that a filter change hides is cleared, on
  the overlay and on each instrument's view.
- FTIR (and any other non-LDIR) pairs against the reference take the per-run
  gate (3 x the fitted positional error, 10-50 um) when the fixed 50 um gate
  would let in more than `chance_share_warn` (20%) chance pairs, and keep
  50 um otherwise: FTIR has a tail of true pairs at 4-6 sigma (dataset A: 3 of
  49 at 41-48 um), which a 3 sigma gate on a sparse filter would lose for
  nothing. Field sample A, all six PerkinElmer segments unfiltered: sigma
  12.4 um, 39% chance pairs at 50 um, so ~37 um. LDIR keeps its per-run gate.
  Aligning FTIR to LDIR instead of Raman (open decision) is dropped: with the
  six segments the FTIR-Raman landmarks are confident (35 pairs, p = 4e-40).
- Agreement: a pair in which either identification is a reference chemical
  (family "Other compound": a drug, solvent, oil, reagent from the spectral
  libraries) is Unresolved, not Disagree, and two different such chemicals no
  longer count as a family hit. The Raman libraries hold almost no
  natural-fibre references, so natural particles take a chemical's spectrum:
  field sample A, FTIR (PerkinElmer)-Raman family agreement 26% (13-45%) of
  27 resolved pairs instead of 7% of 107, with 81 unresolved. Without the
  licensed library index no name is "Other compound" and nothing changes.
- Viewer overlay, multi-instrument option: a particle is ringed when the
  shown pairs -- with Raman or direct (FTIR (Bruker) <-> FTIR (PerkinElmer),
  ... <-> LDIR) -- link it into a group of three or more instruments
  (`link_groups()`). Before, only PerkinElmer + Raman + LDIR triplets were
  ringed, never the Bruker particle, and triplets of large particles whose
  LDIR leg lay in the gate widened for their size lost the ring (dataset A:
  4 of 28). Hover and click also find particles paired only directly (e.g.
  FTIR + LDIR without Raman) and show the whole group; Clear also empties the
  per-instrument highlight selections.
- Viewer: the Summary detection plot calls `shiny::validate()` explicitly; with
  jsonlite attached in the session its `validate()` masked Shiny's and the
  page failed ("is.character(txt) is not TRUE").
- Viewer overlay: a symbol view (default) draws each group of linked
  particles once, as a circle in four fixed quarters (top-left FTIR
  (PerkinElmer), top-right FTIR (Bruker), bottom-left Raman, bottom-right
  LDIR), filled where that instrument found the particle; colours from the
  Okabe-Ito palette, checked for deuteranopia, protanopia and tritanopia.
  A combination list with counts filters the groups (e.g. only
  PerkinElmer + LDIR). The former view stays as "Raw positions".
- Viewer: one colour-blind-safe instrument palette (Okabe-Ito) across the whole
  app and the report -- FTIR (PerkinElmer) yellow, FTIR (Bruker) reddish
  purple, Raman blue, LDIR vermillion -- one exact colour per instrument
  everywhere; labels are badges filled with it (black or white text). Particles without a partner are grey on
  every instrument (formerly a second colour each, e.g. green vs red), the
  pair-confidence gradient is viridis (formerly red-orange-green), and the
  size histograms take the instrument colour. Overlay: the per-instrument
  filters sit side by side below the image, under the Match Details box;
  background image and offsets at
  the bottom of the sidebar. The overlay's LDIR match-gate slider is
  removed: LDIR pairs are counted with the run's own gate (the per-run gate
  the pipeline matched with). The Match Details table has fixed rows (Particle
  ID, Material, Quality, Feret Max, Position) and a column for each of the
  four instruments, dashes where one has no particle, so it keeps its height. A global
  microplastics choice in the sidebar (all particles / plastics / synthetic
  only) sets the four instruments' material lists at once. Material lists:
  checkbox and label centred on each other, and a short list centred in its
  box (a long one scrolls from the top).
- Viewer: the run list names each run's input folder (after "My Documents"),
  e.g. `2026-10-28_1 — Automatisations/MPs/.../Bora2025/A`.
- Precision study after ISO 5725-2 (`R/precision_study.R`,
  `tools/precision_study.R`, viewer tab "Precision"): the same filter
  measured n times on each instrument; particle counts per polymer family and
  size class; repeatability, between-instrument and reproducibility SDs with
  95% intervals, r / R limits, CVs, Mandel's h and k with indicator levels
  (checked against their null distributions), and the replicate variance
  against Poisson counting noise. CSVs and a PDF report.
- Replicate tool (`R/reproducibility.R`, `tools/reproducibility.R`), four
  fixes: run-to-run matching uses the pipeline's matcher (per group of nearby
  particles; was a dense n x n matrix, ~1.25 GB per pair for 12 500 Raman
  particles); registration starts from the pipeline's landmark search on the
  200 largest particles (scale 1, no mirror), so a remounted filter at any
  angle aligns (was: start at 0 deg); the gate is 3x the positional error
  fitted to each pair of runs, 10-75 um (was a fixed 75 um), with the chance
  share and p_true per link; links are merged most confident first and never
  join two particles of one run (was: union-find kept the first of two
  silently). Synthetic dense test (12 000 particles, 3 replicates at 0 / 90 /
  180 deg): rotations exact, 0.6% of groups impure, detected-in-all 8 671 vs
  8 691 true, 27 s. `--design design.csv` runs every instrument of a
  precision-study design.
- Precision study and replicate tool from pipeline runs: one run per
  replicate, `--runs <run folders>` for `tools/precision_study.R` and
  `tools/reproducibility.R`, and in the viewer's Precision tab (select runs,
  Compute). The runs' instrument tables are used (stitched PerkinElmer
  segments, LDIR joined to its image coordinates), the counting cutoffs come
  from the first run's config; no raw files to name.
- Precision study views: a group reported by one instrument only is marked
  "*" (an identification difference, not a precision) and left out of the
  Mandel h / k plots, which state their ceilings ((p - 1) / sqrt(p) and
  sqrt(p)); a short explanation under every table and figure, in the viewer's
  Precision tab and the PDF report; the counts-per-replicate plot is
  interactive (plotly: hover a dot for its replicate, a bar for mean and SD)
  with the Summary tab's switches (all particles / plastics only, synthetic
  only / synthetic + semi-synthetic); new total group "Synthetic".
- Precision report: the first page opens with a short results paragraph for
  the synthetic polymers (`precision_summary_text()`), written from the
  numbers: mean count, CV_r / CV_L / CV_R with r and R, the instrument share
  of the reproducibility variance, the instrument range, Mandel flags,
  counting-noise check and the size classes with the highest / lowest CV_R.
  Study folders written before the "Synthetic" group get it on reading,
  summed from the synthetic family counts (the same count) with its
  statistics, so their summary and tables are complete.
- Precision tab: the study selector names each study like the run list
  does: study folder, its runs (or number of export files) and the input
  folder of the data (`precision_study_labels()`).
- File input (`main.R`): a list of instruments first, so only their dialogs
  open (Cancel there ends the run), and a confirmation of the chosen files
  before the run starts (No ends it) -- no more cancelling through every
  remaining slot after a wrong file. The confirmation is a Tk window as wide
  as the longest file name (Windows message box when Tk is unavailable).
- Viewer: the Precision and Replicates tabs resolve their results folders
  against the project folder (`project_path()`), so a study computed in the
  viewer lands in the pipeline's `output/precision/`, not in
  `shiny_app/output/precision/`.
- FTIR / Bruker reader: coordinates written as "[x,y]" (no semicolon, one
  comma; an occasional Lumos export glitch) are read with the comma as the
  x/y separator, with a warning naming the file and the number of rows,
  instead of failing with "could not be parsed as [x;y]".
- Images: a 32-bit BMP whose alpha channel is all zero (ImageMagick reads it
  as fully transparent; suspected for the Bruker Lumos background image) is
  drawn opaque, in the viewer and in the pipeline's reader
  (`opaque_if_blank()`). Before, the image loaded but showed nothing.
- Report: input file names on the title page in full (on their own line,
  broken at a space when too long; a stitched PerkinElmer table also names
  its segments); wide tables (detection rates) are fitted to the page (long
  cells on two lines, then a smaller font); stacked bars no longer drop the
  natural and inorganic families -- they had no colour, and an NA fill is
  drawn as nothing. One family palette (`FAMILY_COLOURS`, `family_colour()`)
  replaces four copies, in the report and the viewer.
- FTIR (Bruker) image placement from the OPUS values of the scan
  (`opus_ftir_bruker_image`: pixel size, bitmap position, image size, map
  origin; pre-filled for Faanui SW1L R4, 2026-07-27). The Lumos export writes
  no metadata, so the values are copied from OPUS; they are checked against
  the image size and the particles and ignored with a warning when they belong
  to another scan. The particle-extent fallback drew this image 25% too small.
- Alignment pose limits per instrument (`align_pose_limits`): FTIR (Bruker)
  and FTIR (PerkinElmer) are searched without mirror and at scale 0.97-1.03,
  in every tier; the pose
  check counts mirrored poses only when they were searched.
- Alignment on image spots: when an FTIR-type particle list cannot fix its
  pose ("not determined"), the pose is fitted on the particle-like spots of
  its exactly placed image (background-flattened, within the particle extent)
  and kept when it passes the same chance test (`align_use_image_spots`,
  `image_spot_cloud()`, `align_and_match(image_cloud)`). The spots are
  fitted to the reference's largest particles of any material
  (`align_image_spots_ref_max`), not to its plastic anchors: a field sample's
  few plastics (52 Raman anchors) left the spots without partners.
- Image-spot alignment, checked on the Faanui field sample (Lumos photo,
  OPUS values, Raman): the pose search on spots is now a rotation sweep with
  translation voting on the 300 largest spots against the 1500 largest
  reference particles (`vote_align()`, `fit_pose_spots()`); RANSAC and the
  global registration (random 150-point subsamples, 200 um tolerance) found
  no pose in the dense field. Result: rotation -4.79 deg, scale 0.999, 231
  of 300 spots paired (p = 7e-128; LDIR -> Raman on the same filter -4.76
  deg).
- Lumos table fitted to its own image (`fit_table_to_image()`,
  `ftir_table_to_image_fit`): the table's y runs ~0.7% short of the image
  (it converts both axes with the map's x step) plus a small shift; per-axis
  scale and shift are fitted to the particles visible in the image and the
  table corrected into the image frame. Faanui: median distance of a Bruker
  particle to the nearest Raman particle 44 um -> 9 um; Bruker-Raman pairs
  6 -> 12. Confirmed on the photo: the table's y points up from the map
  origin.
- Viewer overlay: "Number all particles" puts each instrument's ID in its
  corner of the marker (the symbol view's corners) in the instrument's
  colour, so a matched pair's IDs no longer overprint (`add_overlay_labels()`).
- LDIR particle outlines: with the exact `.sam` join the run writes
  `02_joined/ldir_outlines.csv` (each particle's outline, native LDIR frame;
  `read_ldir_sam_particles()` keeps the vertices, `join_ldir_by_sam()`
  converts them with the overlay's pixel -> um map). The viewer draws them as
  filled shapes under the points in the LDIR tab (native and aligned) and in
  both overlay views (`ldir_outline_polygons()`: in the aligned frame each
  outline is anchored on its particle and turned with the native -> aligned
  map). Manual LDIR join corrections are not applied after the `.sam` join.
- Viewer: the four instrument tabs and the overlay open with only the
  synthetic material families ticked (all families when the data has no
  synthetic one); the overlay's microplastics choice defaults to "Synthetic
  only". The "all" / "plastics" links and the radio buttons widen it.
- LDIR join from the Clarity project file (`.sam`): the file (decoded from
  Clarity 1.7.27) stores each particle's ID, outline (pixels of the IR scan
  image = the analyzed overlay's grid, y from the bottom) and area / width /
  height. `read_ldir_sam_particles()` scans it for the particle records;
  `join_ldir_by_sam()` picks the particle group whose IDs and areas match
  the Excel table and gives each row the overlay blob its outline covers
  (`coord_source = "sam"`). Used automatically when the only `.sam` next to
  the LDIR Excel (or `ldir_sam_path`) fits; else the size / shape / colour
  join. Faanui: A1's outline 337-467 x 1884-1920 px = 650 x 180 um, area
  39300, the Excel values, on the overlay particle at the same pixels.
- LDIR join: colour classes of the analyzed image. The LDIR "analyzed"
  export colours every particle by its identification class (palette
  reused when there are more classes than colours). `ldir_colour_classes()`
  matches the colours to the table's classes by count (no legend needed;
  left-over classes allowed in the colours with surplus blobs; equal counts
  share) and the join adds a cost (`ldir_join_weight_colour_class`, 5) for a
  row on a blob of another class, in every pass. Faanui field sample: 10
  colours for 14 classes, counts exact (Undefined 946 = rows below quality
  0.85); without the term only 54% of the rows sat on a blob of their own
  class, with it 99.9%; LDIR-Raman family agreement where both identify
  9% (1 of 11) -> 41% (9 of 22); LDIR polyethylene on Raman LLDPE/paraffin
  8 of 8. The extraction records each blob's modal colour (`mode_rgb`).
- LDIR join check: new circularity statistic (LDIR table vs Raman partner;
  circularity is not used by the join, so unlike size it tests whether a row
  sits on the right particle, not just one of the right size; the Raman
  reader keeps the exported circularity). The family statistic reports the
  highest agreement a perfect join could reach (`max_possible`) and is
  informative only when that is at least 0.2 above the random join, so a
  sample where the instruments name different families (Raman reference
  chemicals against LDIR natural materials) no longer counts as a test of the
  join. A warning when sizes agree but circularity does not. Dataset A:
  circularity 0.75 (p < 0.001); Faanui field sample: 0.20 (p 0.04).
- Viewer: the FTIR (PerkinElmer) and FTIR (Bruker) tabs frame the whole
  background image as well as the particles (an exactly placed image is
  larger than the particles' extent and was cropped).
- Run: the Bruker image object is recorded for an OPUS placement (it failed
  with "subscript out of bounds").
- Viewer overlay, symbol view: the "Found by" legend failed ("`breaks` and
  `labels` must have the same length") once an instrument was hidden; it
  now labels only the shown instruments.
- `docs/roadmap.md` (open work and open identification questions) replaces
  the internal pre-release to-do list; `docs/ai_assistance.md` re-measured.
- A Tier 2 (anchor) alignment is "not determined" unless, after ICP, more
  anchors pair within the gate than the pose search finds by chance
  (`align_determined_p` 0.01); its pairs are written but not scored, pairs
  through it (LDIR-FTIR, triplets, Bruker-PerkinElmer) are skipped, and the
  report says so. Field sample A: both FTIR exports (pre-filtered to 15 and
  5 plastics) cannot fix a pose.
- The LDIR "tiled/repeated" image warning compares the quadrants' detail
  (correlation after removing smooth shading) instead of their mean and SD,
  which matched on every evenly lit filter image and warned on every run.
- Viewer: material filters have "plastics" (synthetic + semi-synthetic, as
  in the Summary tab) and "synthetic" quick selections; the boxes no longer
  appear unticked on load; no Raman image-scale warning when the image is
  placed from the scan's own WITec placement file (the particle-area estimate
  reads ~3x too coarse on a downsized field-sample image).
- The WITec placement file is also found by its content (any .txt next to
  the image with Width, Height, X, Y; of several, the one that puts the most
  particles on the image).
- **(results)** Material agreement: family agreement is primary, exact polymer
  secondary; only identifications above each instrument's cutoff (FTIR AAU
  0.70, Raman HQI 70, LDIR 0.85) and not "unknown" are scored; unresolvable
  name pairs form an *Unresolved* tier; rates are over resolved pairs.
  Triplets apply the same gate.
- **(results)** Acrylic polymers (incl. polyacrylonitrile) are *Synthetic*.
- The PerkinElmer and Bruker FTIR paths share one `align_and_match()`;
  `main.R` is file input and config only.
- Python is required for LDIR images (no R fallback); dependencies declared
  in `DESCRIPTION` and `inst/python/requirements.txt`.
- The LDIR coordinate-swap file is found under any name containing
  coord/cord and swap.
- **(results on other data)** The landmark tier counts one-to-one landmark
  pairs (`landmark_min_pairs`, see above); the race between RANSAC and global
  registration is decided on one-to-one pairs. Dataset A unchanged.
- **(results)** Composite (1:many) matches no longer share a Raman fragment.
- **(results on large samples)** Matching is optimal (Hungarian) for any
  number of particles; it used to switch to greedy above 2,000 particles on
  the smaller side.
- Explicit anchor polymers for Tier 2 alignment (`align_*_materials`) are
  off by default (`NULL`); see the field-sample quality control above for the
  default Tier 2 anchors.
- Triplets carry `direct_ldir_ftir_match`; approximate image placements are
  labelled in the viewer and report; debug trace IDs no longer default to
  dataset A's particles.

### Fixed
- Optimal matching built one dense n × n cost matrix (n = the larger
  particle set): 1.7 GB and most of the run time for a 14,500-particle
  Raman field sample. It now solves each group of particles that can pair
  within the gate on its own; the result is identical (same pairs and
  scores; checked against the dense solve), matching takes seconds.
- Viewer: run images were read at full resolution; a field-sample
  micrograph (or the original file, when the run's downsized copy could not
  be found) took ~10 GB of memory per 400 MB image and minutes to draw.
  Images are now resized by ImageMagick to at most 3000 px before they are
  read into R (same placement); a moved run folder uses its own `inputs/`
  copy before the original. Sample B (12000 px): 11 GB -> 2 GB, viewer ready
  in 16 s instead of 96 s.
- Raman images of 1-2 GB were not downsized: ImageMagick refused them under
  its default resource limits ("cache resources exhausted"), the run went on
  with only a WARN, and the viewer then loaded the original. Large BMPs are
  now downsized strip by strip from disk (`read_bmp_downsized()`, < 1 GB of
  memory, ~30 s for 1.4 GB), in the pipeline and in the viewer.
- Viewer: "Ignoring unknown parameters: label.size" with ggplot2 >= 3.5.
- Report: a "Matching Quality per Instrument Pair" page (gate, pairs,
  distance median / p90, pairs expected by chance, scored pairs, family
  agreement); FTIR (Bruker) in the size distributions and statistics; the
  title page no longer runs off the page; the input-file list fits.
- The Raman image auto-calibration cross-check (with a WITec placement file)
  is off by default (`raman_placement_cross_check`): 7 min on a field sample,
  and it does not change the placement.
- Viewer: the "Highlight particle" lists sent every particle ID to the
  browser, which froze it on field samples; they now load on demand
  (type to search).
- Viewer and report: the instrument views said "matched to Raman / FTIR"
  whatever the run's instruments; they name the run's partners.
- An Excel export whose sheet is not called `Long_Table` failed ("Sheet
  'Long_Table' not found"); a workbook with a single sheet is now read from
  it, and with several sheets the error lists them.
- **(results)** The PerkinElmer library label "PolyEthylen" was classified
  "Other polymer"; `inst/materials/ftir.csv` now translates it to
  polyethylene (PE).
- Viewer: a missing table was silently replaced by another one whose name
  starts the same (`$` partial matching on R lists): e.g. with no unmatched
  FTIR (PerkinElmer) particles, `unmatched_ftir` returned the unmatched FTIR
  (Bruker) particles, shown as PerkinElmer ones. Every table now has an
  explicit entry.
- **(results)** Images read through magick had scrambled pixels (wrong array
  layout), which misplaced the FTIR background image.
- **(results)** Coarse RANSAC could drop scale 1 from its candidates when a
  few particles lay outside the shared field, then align 4% off scale.
- Fallback translation of the coarse pose; deterministic subsampling in
  alignment and diagnostics.
- Readers fail on inputs that would be read into wrong numbers (decimal
  commas, pixel instead of µm coordinates, duplicate IDs, empty files).
- The run folder is byte-reproducible (PNG timestamps removed).

### Removed
- The unused name-based file sorter (`collect_files_interactive()`,
  `detect_instrument()`, `group_files_by_instrument()`) and `main.R`'s disabled
  `input_mode <- "interactive"`. It filed `FTIR_bruker.csv` under PerkinElmer
  (the pattern `FTIR` was checked before `Bruker`) and kept only the last file
  of each kind per instrument; the one-dialog input replaces it.
- The LDIR scan-order test (could not detect a bad join), the R fallback for
  LDIR detection, the unused `material_map_*` config keys, the rotation
  warning, `normalize_coordinates()`.

## [0.1.0] — development, February–October 2026

FTIR (PerkinElmer, Bruker) / Raman / LDIR ingestion, LDIR particle detection
from images, tiered alignment (landmarks, RANSAC, global registration, ICP,
TPS), one-to-one matching, tiered material agreement with family rules and an
optional spectral-library index, diagnostics and report, Shiny viewer with
multi-run comparison and reproducibility tools. History in git (pull requests
#1–#207).
