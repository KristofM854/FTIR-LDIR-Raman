# Multi-Instrument Microplastic Particle Matching Pipeline

Spatial alignment and material cross-validation of microplastic particles detected by **FTIR** (PerkinElmer Spotlight, Bruker LUMOS), **Raman** (WITec) and **LDIR** (Agilent 8700) microspectroscopy on the same filter sample.

Version 1.0.0 · [Changelog](CHANGELOG.md) · [Validation](docs/validation.md) · [Input format](docs/input_format.md) · [Roadmap](docs/roadmap.md) · [How to cite](#citation)

## What it does

When the same filter is analysed by multiple instruments, each produces its own particle list with coordinates, sizes, and material identifications. This pipeline:

1. **Ingests** tabular data and companion images from up to four instruments (two FTIR, Raman, LDIR) into one checked particle table per instrument; any other instrument's table can be read through a column mapping
2. **Extracts spatial coordinates** for LDIR via a Python-based image processing backend (scipy/numpy sigma-clipping + auto-tuned threshold)
3. **Aligns** coordinate systems using a tiered approach (Landmark → RANSAC → ICP)
4. **Matches** particles one-to-one across instrument pairs (each instrument ↔ Raman, plus LDIR↔FTIR and Bruker↔PerkinElmer / LDIR)
5. **Identifies triplets** — particles detected by FTIR (PerkinElmer), Raman and LDIR together, with material-agreement quality scoring
6. **Compares** material identifications: family agreement (primary) and exact-polymer agreement (secondary), counting only identifications each instrument trusts; unresolvable name pairs are flagged for inspection
7. **Checks** itself: chance-match estimates, the LDIR image join against Raman, full provenance of every run
8. **Exports** matched pairs, agreement statistics, diagnostic plots, a PDF/HTML report and a Shiny viewer

## Pipeline overview

![Pipeline overview: inputs, ingest and checks, prefilter and normalisation, alignment to the Raman frame, matching, agreement, outputs](docs/pipeline_overview.svg)

## Quick start

With the prerequisites below installed, run the bundled example (one filter
measured with all four instruments, `examples/dataset_A/`) from the
repository root:

```bash
Rscript examples/run_example_A.R        # results in output/<date>_<n>/
```

It takes about 1–2 minutes. Open the results with the viewer
(`shiny::runApp("shiny_app")`).

### Prerequisites

**R (≥ 4.1)** — the code uses the native `|>` pipe. Install the full package set:
```r
install.packages(c(
  "base64enc", "clue", "ggplot2", "ggrepel", "gridExtra", "gtable", "jpeg",
  "jsonlite", "magick", "plotly", "png", "RANN", "readxl", "reticulate",
  "rintrojs", "shiny", "shinyFiles", "zip"
))
```
(`DESCRIPTION` is the authoritative list.)

**Python 3** is **required for LDIR image analysis** (FTIR/Raman-only runs do not need it):
```bash
pip install -r inst/python/requirements.txt    # numpy, scipy, Pillow
```

The Python backend is called through `reticulate`. There is no R fallback: if
Python or one of its packages is missing, the run stops before the LDIR image
step and says what is missing. Nothing is installed automatically. To pin a
specific interpreter, set `RETICULATE_PYTHON` (e.g. in `~/.Renviron`) before
launching R; otherwise a standard Windows install or `python3`/`python` on
`PATH` is used.

#### Reproducible environment

`DESCRIPTION` declares the dependencies and `renv.lock` records the versions
used. To install exactly those versions with [`renv`](https://rstudio.github.io/renv/):
```r
install.packages("renv")
renv::restore()
```

### Running the pipeline

**Any two or more instruments** can be combined (Raman, FTIR PerkinElmer,
FTIR Bruker, LDIR). The shared frame is Raman when it is present, else FTIR
(PerkinElmer), else FTIR (Bruker); every other instrument is aligned into it
and every pair of instruments is matched. LDIR is never the frame (its
coordinates usually come from its image), so LDIR needs Raman or an FTIR.

**Option A — One dialog** (default): `source("main.R")` opens one file dialog;
select every file of the sample at once: the instruments' tables and images
and their side files (`.sam`, placement `.txt`). Other files
in the selection are listed as not used. Each file is recognised by its
content (`R/00b_file_input.R`), not its name:

| File | Recognised by |
|---|---|
| FTIR table | `Identifier`, `Coord. [µm]`, `Max AAU score` columns; PerkinElmer or Bruker from its paired image (same file name), the file name (`perkin`, `spotlight` / `lumos`, `bruker`) or the other FTIR table |
| Segmented PerkinElmer scan | FTIR columns and names ending `M1` … `Mn`; also found in a subfolder of the selected files' folder (a dialog selects one folder's files). With a single PerkinElmer table also selected, you choose which one to use |
| Raman table | `Particle Name`, `HQI`, `Visual Center Point X` (WITec) |
| LDIR table | Excel `Particles` sheet (`Identification`, `Quality`) |
| LDIR analyzed image | a few flat colours on black; paired with its LDIR image by name or size |
| LDIR image | paired with the analyzed image; otherwise a PNG no other rule claims (only Clarity exports PNG; with two such PNGs you are asked) |
| Bruker image | 32-bit BMP (Lumos camera); any image format (e.g. the lossless PNG copy of that BMP) with an OPUS placement `.txt` of the same name next to it, or named like the Bruker table |
| Raman image | BMP over 100 MB, BMP mosaic without a resolution field, or the aspect ratio of the WITec `.txt` |
| Bruker OPUS values (`.txt`) | `PixelSizeX`, `Pos. X`, `Map Origin X`, … lines (see below) |
| `.sam`, WITec `.txt`, FTIR placement `.txt` | their content (Clarity signature; `Width`/`Height`/`X`/`Y`; first line) |

A question appears only where the content cannot decide: two candidates for
one role (e.g. two Raman tables from different spectral libraries, or two
`.sam` files), an FTIR table or image whose instrument nothing reveals. A last
window lists every file with its role and why: No ends the run, e.g. after a
wrong file. At least two instrument tables are needed.

**Bruker Lumos image placement.** The Lumos export writes no placement for its
image, and registering the image on its particles often fails. Put the scan's
OPUS values in a text file next to the image, named like it
(`<image name>.txt`); copy `inst/templates/opus_placement.txt` and fill in the
values from the OPUS report of the measurement (block "Bitmap": PixelSizeX,
PixelSizeY, Pos. X, Pos. Y, Size X, Size Y; block "Data Parameters":
Map Origin X, Map Origin Y). The image is then placed exactly, which the
alignment on the image's spots needs. Without a file, the config's default
values (the Faanui SW1L R4 A scan) are used and the run log says so; values
set for a run in `config_overrides` win over the file. Values that do not fit
the scan (another image size, or particles outside the image they place) are
ignored with a warning and the image is registered on its particles instead.
Every Lumos image has the same size, so for another scan only the particle
check guards against the default values: give each scan its own file.

`input_mode <- "explicit"` before `source("main.R")` gives the earlier
dialogs instead: the instruments first, then one dialog per data file and
image, with the side files found next to them by name.

**Option B — Paths in a script** (non-interactive):

```r
input_mode <- "hardcoded"
ftir_file  <- "Comparstic Spotlight F2Ba Au 240926.csv"
raman_file <- "Comparstic Raman F2Ba Au IAEA 240930.csv"
ldir_file  <- "Comparstic LDIR F2Ba Au MP2 240925.xlsx"          # optional
ftir_image <- "Average Abs.( Comparstic Spotlight F2Ba Au 240926 ).png"  # optional
ldir_image <- "LDIR_particle_map.png"                             # optional
config_overrides <- list(match_dist_threshold_um = 80)            # optional
source("main.R")
```

Side files are found next to the tables and images by their names. One with
another name or folder is set in `config_overrides`: `ldir_sam_path`,
`ldir_processed_image_path` (the analyzed image),
`raman_image_metadata` (the WITec `.txt`), `ftir_bruker_opus_path` (the OPUS
values `.txt`).

Leave out any instrument (`raman_file <- NULL`, …) as long as two remain.
`examples/run_example_A.R` is a complete example of this.

**Option C — As a function**:

```r
source("R/load.R"); load_pipeline()
config <- make_config(ftir_path = "ftir.csv", raman_path = "raman.csv",
                      output_dir = "output")
config$ldir_path  <- "ldir.xlsx"
config$ldir_image <- "ldir.png"
result <- run_pipeline(config)   # every output also goes to the run folder
```

Results are written to a subfolder under `output/` named by date, the day's
run number and the sample name, e.g. `output/2026-12-02_1_PET_A/`. The sample
name is asked once after the files are confirmed, pre-filled with the last two
folders the input tables share (`…\test-data\PET\A` → `PET_A`); Enter keeps
it. Set `sample_id <- "..."` before `source("main.R")` to skip the question,
or `config$sample_id` when calling `run_pipeline()` (without it the same
folder default is used). The name is also written to every particle table
(`sample_id`); in the folder name only letters, digits, `-` and `_` are kept,
at most 40 characters (long OneDrive paths approach the Windows path limit).

## Input data formats

| Instrument | Format | Key columns |
|------------|--------|-------------|
| **FTIR** (PerkinElmer Spotlight) | CSV (comma-separated) | `Coord. [um]` (bracketed X;Y), `Group` (material), `Max AAU score` |
| **Raman** (WITec) | CSV (semicolon-separated) | `Visual Center Point X/Y [um]`, `Material`, `HQI`, `Feret Max [um]` |
| **LDIR** (Agilent 8700) | XLSX | `Identification` (material), `Quality`, `Width/Height [um]` — **no X/Y coordinates** |
| **FTIR image** | PNG | Chemical absorption map exported from the FTIR instrument |
| **LDIR image** | PNG | Colored particle map exported from Agilent LDIR software |

The ingest module auto-detects CSV delimiters and handles encoding differences (Latin-1, UTF-8).

**Segmented PerkinElmer exports.** The current Spotlight software exports a
whole-filter scan as six segments (`…M1.csv` … `…M6.csv` and
`…_M1.bmp` … `…_M6.bmp`), each in its own coordinate frame. Select any one
segment table as the FTIR file and any one segment image as the FTIR image
(the tables and images may be in different folders): the pipeline finds the
other segments, stitches them (2 x 3 grid filled column by column, 2 µm per
pixel) into `inputs/ftir_stitched/` of the run, checks that the particles
land on particles in the stitched image, and continues with the stitched
table and image, placed exactly. A segment without particles may have no
table; all six images are needed. `Rscript tools/stitch_ftir_segments.R
<folder> [output folder]` does the same on its own. The stitched image's
placement is written next to it (`<name>_stitched.txt`); the pipeline reads
such a file for any FTIR image unless `ftir_image_width_um` / `_height_um` are
set in the config. This is a workaround until the software exports one file
per scan. The grid (2 x 3, filled
column by column) and the image scale (2 µm per pixel) are those of the
current exports.

Tables in any other layout are read with the column-mapping reader: name, in
an R list or a JSON file, which column holds each field and the units
(`config$<role>_column_map`). Every reader returns the same canonical particle
table, which is checked before the pipeline continues. Instrument labels the
material rules do not know can be translated per instrument in
`inst/materials/<role>.csv`. See [docs/input_format.md](docs/input_format.md).

## Pipeline architecture

```
main.R                          # File input + config, then run_pipeline(config)
R/
  00_config.R                   # All tunable parameters
  00b_file_input.R              # Input files recognised by content (one-dialog input)
  particle_contract.R           # Canonical particle table / image object + validators
  01_readers.R                  # read_instrument(): reader per role, column-mapping reader, material tables
  01_ingest.R                   # FTIR + Raman CSV/Excel parsing
  01b_ingest_image.R            # Connected-component helpers for image segmentation
  01c_ingest_ldir.R             # LDIR Excel parsing + image coordinate extraction
  02_prefilter.R                # Quality/size pre-filtering
  03_normalize.R                # Coordinate centering
  03b_landmark_align.R          # Tier 1: large-particle landmark alignment
  04_ransac.R                   # Tier 2: RANSAC with rotation grid search
  05_transform.R                # Affine transform helpers
  06_icp_refine.R               # Iterative Closest Point refinement
  07_match.R                    # Nearest-neighbor spatial matching
  08_agreement.R                # Material agreement scoring
  08b_material_map.R            # Polymer family classification & equivalence mapping
  09_diagnostics.R              # Overlay plots, histograms, confusion matrix
  10_export.R                   # CSV/PDF/TXT export
  load.R                        # load_pipeline(): packages + modules
  align_helpers.R               # Pose search primitives, anchors, chance of a random partner, pose significance
  rate_intervals.R              # Wilson intervals
  detection_rates.R             # Detection rates by size, partner status
  size_agreement.R              # Size agreement of matched pairs (Bland-Altman, Lin's CCC)
  ldir_sam.R                    # LDIR particle outlines from the Clarity project file (.sam)
  ftir_image_placement.R        # FTIR image placement, image spots
  ftir_segments.R               # Segmented PerkinElmer exports (temporary)
  10_alignment_diagnostics.R    # LDIR alignment residuals and audit
  reproducibility.R, precision_study.R   # Multi-run tools (tools/*.R)
  ldir_join_check.R             # LDIR image join checked against Raman
  measure_raman_placement.R     # Raman image placement (WITec file, auto-calibration)
  align_and_match.R             # Reference frame (Raman, else FTIR); align + match + agreement per pair; triplets
  ldir_stage.R                  # LDIR: image coordinates, alignment, matching
  run_pipeline.R                # run_pipeline(config): the whole run as one function
  utils.R                       # Logging, geometry, transform utilities
  utils_python.R                # Reticulate bridge for Python LDIR detector
inst/
  python/
    particle_detector.py        # Python LDIR particle detection backend (+ its tests)
  materials/                    # Per-instrument material tables (user-extendable)
shiny_app/
  app.R                         # Interactive viewer
  global.R                      # Data loading for Shiny
tools/
  validation.R                  # Null model, sensitivity sweeps (docs/validation.md)
  material_vocabulary.R         # How each material label of a run was classified
  regression_fingerprint.R      # Compact summary of a run (regression test)
  stitch_ftir_segments.R        # Join segmented PerkinElmer exports on their own (temporary)
examples/
  dataset_A/                    # One filter, all four instruments
  run_example_A.R, validate_example_A.R
```

### Alignment strategy (FTIR ↔ Raman)

The coordinate systems from FTIR and Raman differ in origin, rotation (often ~180°), and sometimes scale. The pipeline finds the spatial transform in three tiers:

Landmark alignment (Tier 1) is purely **geometric**. The fallback (Tier 2) aligns on the plastics that pass each instrument's quality cutoff: on a field sample (12 000+ Raman particles on one filter) every particle has a chance partner within the inlier distance, so a purely geometric search cannot tell poses apart. Material decides only where the instruments sit relative to each other; which particles are compared, and how they agree, is decided afterwards on all particles that pass the quality cutoff.

1. **Tier 1 — Landmarks**: Particles ≥ 100 µm and fibers (aspect ratio ≥ 3) are matched between instruments. If no particle clears 100 µm, the 12 largest (≥ 30 µm) are used instead — landmarks are conspicuous *relative to the sample*, which matters on field samples where nothing is 100 µm. If enough landmarks agree (≥ 5 one-to-one landmark pairs, residual < 50 µm, and far more pairs than chance at the landmark density, Poisson p < 10⁻⁸), Tier 2 is skipped. The share of landmarks that pair is not used: on field samples each instrument finds many landmarks the other does not, and a handful of landmarks against a dense reference pair well at random. A Tier 2 pose counts as determined only when, after ICP, more anchors pair within the match gate than the pose search finds by chance (p < 0.01, `align_determined_p`); otherwise the instrument's pairs are written but not scored, and pairs through it are skipped.

2. **Tier 2 — RANSAC + global registration**: Two aligners run and the one giving more one-to-one pairs wins. The coarse RANSAC does a rotation grid search (1° steps, including mirror check) and refines a similarity transform. Global registration sweeps rotation × scale and recovers translation by voting over all pairwise offsets, scoring one-to-one — more robust when the two clouds overlap only partially. Scales are searched within 0.8–1.25 only (`align_scale_min/_max`, the band ICP enforces): every instrument reports micrometres.

3. **ICP refinement**: Iterative Closest Point polishes the transform using all particles ≥ 20 µm, with reciprocal nearest-neighbour filtering and 10% trimming of worst pairs.

The same RANSAC + ICP pipeline is applied separately to align **LDIR → Raman**,
with the same test of whether the pose is determined.
Without Raman the same steps align every instrument to FTIR (PerkinElmer),
else FTIR (Bruker); the Raman-only alignment filters (`align_raman_min_size_um`,
the HQI filter on anchors) then do not apply.

Tier 2 anchors (`align_anchor_plastics = TRUE`): plastics (synthetic polymer families) passing the instrument's quality cutoff; with fewer than `align_min_anchor_count`, all quality-passing particles, then all. `align_ftir_materials` / `align_raman_materials` / `align_ldir_materials` set explicit anchor polymers instead (e.g. PET and PP on spiked lab samples).

### Matching

Only particles that pass their instrument's quality cutoff are paired (FTIR
AAU ≥ 0.70, Raman HQI ≥ 70, LDIR ≥ 0.85, the cutoffs of the agreement
scoring; `match_quality_filter`). The others are never scored, and on dense
field samples they only add chance partners; they stay in the aligned tables
and the viewer. Particles are paired one-to-one (Hungarian algorithm) within
a distance gate (50 µm, 20 µm for LDIR; against the reference, LDIR always and
the other instruments when 50 µm would let in more than 20% chance pairs take
3σ of the positional error fitted to that run's alignment, 10–50 µm; wider for large
particles: 0.15 × major axis), minimising the summed cost. The
cost is the centre-to-centre distance in µm plus small unitless size and
shape terms, 0.3·|ln(area ratio)| + 0.3·|ln(Feret ratio)| + 0.1·(relative
aspect-ratio difference). These add less than 1.5 µm even for a tenfold size
difference, so **matching is effectively by distance**: size and shape only
decide between candidates whose distances differ by about a micrometre.

**Large particles (extent rule).** Instruments place the centre of a large or
elongated particle differently (example dataset: 50–110 µm apart for particles
of 200–450 µm), so the distance gate alone leaves the same particle unmatched
on both sides. Two particles therefore also pair when one centre lies within
the other's extent (distance ≤ 0.5 × the larger major axis,
`match_extent_factor`) and their sizes are similar (Feret max within a factor
2, `match_extent_max_size_ratio`). An instrument may also list one particle as
several: a particle left without a partner whose centre lies within the extent
of an already paired particle is attached to it as an *additional* pair. Both
rules apply only where an unrelated particle of comparable size within that
radius is unlikely (≤ 20%, `match_extent_max_chance`; ≤ 5% for an additional
pair, `match_additional_max_chance`), so they switch themselves off on a
dense field. The match tables say how each pair was made
(`match_rule`: `distance` / `extent`; `pair_type`: `primary` / `additional`).
The primary pairs are one-to-one; agreement and triplets use only those, the
detection rates count every paired particle as found.

Every run estimates, for every instrument pair, how many of its pairs a
random arrangement would also give (reference density within the gate;
logged, `07_diagnostics/chance_pairs.csv`, WARN above 20%). On a dense field
sample this tells whether the pairs can be interpreted at all.

### LDIR coordinate extraction

The Agilent 8700 LDIR does not export particle coordinates.

**With the Clarity project file (`.sam`)** — the only `.sam` next to the LDIR
Excel, or `ldir_sam_path` in the config — every row is placed exactly: the
file stores each particle's ID and outline, so each row is put at its own
outline (log line "LDIR positions from the .sam file"). The pixel size comes
from the file itself (Clarity's area of every particle is its outline area in
pixels² times the pixel size squared; dataset A: 5.000 µm/px). The LDIR image
(the normal export) only gives the frame's size and the viewer's backdrop:
no analysed image and no image analysis (Python) are needed. An image
exported turned or mirrored against the scan (seen on a field sample: a
quarter turn) is detected from where the outlines fall on its bright
particles; the log says "The LDIR image is turned … against the .sam", the
positions stay the `.sam`'s and the viewer turns the image back. When the `.sam`
does not fit the table (IDs and areas of the rows), the image is analysed as
below.

**Without a `.sam`** the pipeline extracts positions from the companion PNG image:

**Detection (Python, required)**:
- Per-tile iterative sigma-clipping background correction (4×4 grid, scipy Gaussian)
- Global thresholding after background subtraction (not per-tile, because ~3% of particles span tile boundaries)
- Auto-tuned threshold — binary search to match the expected count from the Excel file

The detected blobs are then paired with the Excel rows by size and shape
(the Excel has no coordinates). By default every Excel row receives a
position; a row whose pairing cost exceeds `ldir_match_threshold` keeps its
position but carries a join warning (see the agreement outputs). A "join rate"
is therefore 100 % by construction and says nothing about join correctness.

When the LDIR software's processed overlay (`<image>_analyzed.<ext>`) is
present, its coloured blobs are segmented in R instead (the machine's own
segmentation), and its scale is calibrated so the blob areas sum to the Excel
areas. Python is required for every LDIR image analysis. The overlay colours each
particle by its identification class; the join keeps every row on a particle
of its own colour class (colours matched to the classes by count).

The `.sam` holds the scan's images and spectra too
(dataset A: 172 MB); `tools/strip_ldir_sam.py` copies only the particle records
the pipeline reads into a small file it reads identically (dataset A: 170 kB),
with the original's name and MD5 in its first line. It needs only the Python
standard library:

```bash
python tools/strip_ldir_sam.py "<original>.sam" LDIR_data.sam
```

Where `python` is not on PATH (Windows), call the interpreter the pipeline uses
by its full path (`source("R/utils_python.R"); configure_python()` in R prints
it), in PowerShell with `&`, for example
`& "C:\Program Files\Python314\python.exe" tools\strip_ldir_sam.py "<original>.sam" LDIR_data.sam`.
Keep the original as the raw data, and put only one `.sam` next to the LDIR
table.

From R, `tools/strip_ldir_sam.R` does the same and copies the stripped file
into several run folders: edit `src` (the original), `dirs` (the run
folders) and, if Python is not found, `python_path` at its top, then source
it from the repository root. One project file often holds every replicate of
a filter (A, B, C): the stripped file keeps all its analyses, and each run
uses the one whose IDs and areas match its own LDIR table (log: "analysis k
of n"), so one copy per folder serves them all.

> **Without a `.sam` file the LDIR join is not exact.** The size / shape /
> colour join places every row on a particle, but it can exchange particles of
> similar size and the same colour class, and the join check does not see such
> exchanges (it compares size ranks, which an exchange between similar
> particles leaves unchanged). On the example dataset the size / shape join
> puts 33 of the 40 LDIR rows on the right particle, as its `.sam`
> (`examples/dataset_A/LDIR_data.sam`) shows, and its join check still reads
> size Spearman 0.97. Export the Clarity project file with the scan whenever
> possible; a run without it logs no "LDIR positions from the .sam file" line, and its LDIR
> positions should be checked by eye in the viewer's LDIR tab before the LDIR
> pairs are used.

Pixel centroids are mapped to µm with the image's placement (scan circle =
scan diameter, or the calibrated overlay), recorded per run in
`00_manifest/images.json`. There are no manual corrections of the join: put
the scan's `.sam` next to the LDIR table instead.

**Join check.** After alignment, each run compares what the LDIR table says
about each particle (size, family) with what Raman found at the same place,
against a random re-assignment of the LDIR rows, and logs the result (WARN
when it is no better than random; `07_diagnostics/ldir_join_check.csv`).
On a single-polymer sample only the size statistic is informative.

### Raman particle filtering by pipeline step

| Step | Size filter | Material filter | HQI filter |
|------|-------------|-----------------|------------|
| Spatial transform (landmarks, ICP) | ≥ 20 µm | none | none |
| Tier 2 alignment anchors | ≥ 20 µm | none (optional: e.g. PET / PP if ≥ 4 available) | ≥ 70 if ≥ 4 available, else none |
| Spatial matching | ≥ 20 µm; partners differ ≤ 5× in Feret max | none | ≥ 70 |
| Agreement scoring | all | none | ≥ 70 |

### Three-way triplets

Particles matched by all three instruments are identified by finding the intersection of FTIR↔Raman pairs and LDIR↔Raman pairs that share the same Raman particle ID. Each triplet includes:

- `n_instruments_scored`: sides that pass their agreement quality cutoff and have an identification (0–3)
- `n_instrument_agreement`: count of pairwise family agreements among scored sides (0–3)
- `material_consensus`: "Full agreement", "FTIR+Raman agree", ..., "No agreement", or "Not scored" when fewer than two sides are scored
- `ftir_family`, `raman_family`, `ldir_family` and each side's quality
- `direct_ldir_ftir_match`: whether the triplet's LDIR and FTIR particles are also each other's direct match (FALSE flags a triplet linked only through the Raman particle)

Triplets need Raman, FTIR (PerkinElmer) and LDIR in the run.

## Output files

Each run creates a folder under `output/` (e.g. `output/2026-12-02_1_PET_A/`).
Pair names: `ftir_perkin`, `ftir_bruker`, `raman`, `ldir`.

| Folder / file | Content |
|---|---|
| `00_manifest/manifest.json` | Run ID, git commit, input files with MD5, image assets, stage |
| `00_manifest/config_full.json`, `session_info.txt` | Every parameter as run; R and package versions |
| `00_manifest/images.json` | Placement of every image (pixel size, origin, extent, how it was obtained) |
| `00_manifest/supporting_files.csv` | Side files the run used (LDIR analyzed image, `.sam`, placement files) with their MD5 |
| `01_ingested/<instrument>_ingested.csv` | Canonical particle table per instrument, as read |
| `02_joined/ldir_joined_raw.csv`, `ldir_image_extracted.csv`, `ldir_coord_quality.csv`, `ldir_outlines.csv` | LDIR: image blobs, the joined table, per-particle join cost; particle outlines when the run had a `.sam` file |
| `03_prefiltered/<instrument>_prefiltered.csv` | After the coordinate / size / quality prefilter |
| `04_alignment/transform_params_<pair>.txt` | Transform into the shared frame (scale, rotation, translation, 3×3 matrix, ICP) |
| `04_alignment/aligned_<instrument>.csv` | Every particle of the instrument in the shared frame (`x_aligned`, `y_aligned`) |
| `04_alignment/alignment_summary.csv` | One row per aligned instrument: method, scale, rotation, mirror, residual, pose p-value, whether the pose is determined |
| `05_matches/matched_<a>_<b>.csv` | Matched pairs, both particles' columns, the distance, `p_true`, `pair_type` (primary / additional) and `match_rule` (distance / extent) |
| `05_matches/unmatched_<a>_vs_<b>.csv` | Particles without a partner |
| `05_matches/partner_status.csv` | For every particle (>= the size limit, any quality) and every other instrument: matched, partner below its cutoff, this particle below its cutoff, both below, partner paired elsewhere, partner not matchable (below the size limit or too different in size), nothing found, outside the partner's area (its image mapped into the shared frame; the hull of its particles when it has no image or only an approximate, particle-extent placement) |
| `05_matches/triplets_3way.csv`, `composite_matches.csv` | Three-way matches; 1:many FTIR→Raman fragments |
| `06_agreement/agreement_pairwise_<pair>.csv` | One row per scored pair: tier, exact polymers, families, LDIR join warning |
| `06_agreement/agreement_by_material_<pair>.csv`, `agreement_by_category.csv`, `agreement_summary.csv` | Counts and rates per material / category |
| `07_diagnostics/match_statistics.txt`, `triage_top_pairs.csv`, `tps_*` | Match statistics, pairs to review first, distortion check — for the run's main pair: FTIR (PerkinElmer), else FTIR (Bruker), else LDIR, with the reference |
| `07_diagnostics/ldir_join_check.csv`, `ldir_join_pairs.csv` | LDIR join check |
| `07_diagnostics/chance_pairs.csv` | Per pair: chance pairs expected, positional error sigma, whether the alignment is determined |
| `07_diagnostics/coverage_areas.csv` | The area each instrument covered, as a polygon in the shared frame (its image — for LDIR its scan circle, `ldir_scan_diameter_um`, clipped to the image — else the hull of its particles; column `source`): what "outside the area" means in the detection rates, the partner status and the viewer's Match Details |
| `07_diagnostics/detection_rates.csv` | Per pair and direction, by size class, with 95% intervals: share of one instrument's particles (inside the area the other covered: its image, else the hull of its particles — column `found_by_area`) the other *identified* (paired with a particle passing its quality cutoff) and *detected* (any particle within the gate, chance-corrected) |
| `07_diagnostics/size_agreement.csv` | Per pair, size metric (Feret max; circle-equivalent diameter where both instruments report an area) and size class: n, Bland-Altman on log(size a / size b) — geometric mean ratio with 95% CI, 95% limits of agreement as ratios — proportional bias (slope, 95% CI, p) and Lin's concordance correlation coefficient on log sizes (bootstrap 95% CI). Primary pairs only; the limits of agreement are truncated by the matching size limit (`max_size_ratio`). Method and references (Bland & Altman 1999, doi:[10.1177/096228029900800204](https://doi.org/10.1177/096228029900800204); Lin 1989, doi:[10.2307/2532051](https://doi.org/10.2307/2532051)): [docs/validation.md](docs/validation.md#8-size-agreement) |
| `07_diagnostics/plots/` | Overlays, confusion matrices, distance histogram, ICP convergence, residuals, one size Bland-Altman plot per pair (`size_agreement_<pair>.png`); `all_diagnostics.pdf` |
| `inputs/` | The run's images (copied; downsized above `raman_image_max_px`), previews |
| `debug/` | LDIR alignment diagnostics written by every LDIR run (residuals, overlay, transform audit incl. the LDIR normalisation); more with `debug = TRUE` |
| `particle_report.pdf`, `particle_report.html` | Report (same pages as the viewer's) |

## Shiny viewer

Launch the interactive viewer after running the pipeline:
```r
shiny::runApp("shiny_app/")
```

The viewer includes:
- **FTIR (PerkinElmer) and FTIR (Bruker) tabs**: Native coordinate view with the instrument's image
- **Raman tab**: Native coordinate view
- **LDIR tab**: Native coordinate view with raw / processed / extracted-points image layers (and the particle outlines when the run had a `.sam` file)
- **Overlay tab**: All instruments in the shared coordinate frame, with layers for individual instruments, matched pairs, and triple matches (gold rings). The Raman image is the background when the run has Raman; runs without Raman have no overlay background yet. Hovering or clicking picks only the particles drawn (the quality, size and material filters apply). The **Match Details** table under the plot then looks at *all* particles of every instrument, whatever the filters: the pipeline's partner of the particle if there is one; otherwise the particle the instrument has at that spot (in italics), with a warning why it was not matched (below its quality cutoff, below the size limit, paired with another particle), its distance and the chance of an unrelated particle that close; otherwise "Nothing found within … µm (any quality, any size)" — within the pipeline's gate for the partner status and detection rates: the pair's distance gate, widened to 0.15 × the particle's major axis for large particles — or "Outside the area this instrument scanned (its image)" — the same area as the detection rates (`07_diagnostics/coverage_areas.csv`; runs without that file, or an instrument without an image, use the hull of its particles and say so). So a spot where an instrument found nothing can be told from one where it found something it could not identify.
- **Summary tab**: alignment check per instrument; what each instrument found (materials, sizes); how the instruments agree (pair matrix, matching quality, why particles are not matched, particle groups, material concordance, detection rates by size); the PDF report download
- **Run Info tab**: the run's manifest (input files, parameters) and the supporting files it looked for and used
- **Multi-Run tab**: particles linked between replicate runs of one instrument (below)
- **Precision tab**: results of a precision study (below)

### Precision study (repeatability and reproducibility)

The same filter measured several times on each instrument, e.g. 3 replicates
on each of the four. When the replicates were analysed with the pipeline (one
run per replicate), the runs are all it needs: in the viewer's **Precision**
tab select the runs and click Compute, or
`Rscript tools/precision_study.R --runs output/<run 1> output/<run 2> output/<run 3>`.
The instrument tables come from the runs (stitched PerkinElmer segments, LDIR
with its image coordinates), the quality and size cutoffs from the first
run's config. Without runs: `Rscript tools/precision_study.R design.csv`, where
`design.csv` lists one measurement per row:

```
instrument,replicate,file
ftir,1,C:/data/filterA_perkin_run1.csv
ftir,2,C:/data/filterA_perkin_run2.csv
raman,1,C:/data/filterA_raman_run1.csv
...
```

(`ftir` = PerkinElmer, `ftir_bruker`, `raman`, `ldir`; for a segmented
PerkinElmer scan any one segment table; without arguments the script asks for
the files.) The measurand is the particle count per filter, per polymer family
and size class, counted as in the pipeline (≥ 20 µm; polymer groups only
particles passing the instrument's quality cutoff). No particle is matched
between measurements, so remounted, rotated filters and field samples need no
images. Following ISO 5725-2, with the instruments as the "laboratories": the
repeatability SD s_r, between-instrument SD s_L and reproducibility SD s_R
(with 95% intervals), the limits r and R, the CVs, Mandel's h and k with their
indicator levels, and each instrument's replicate variance against Poisson
counting noise. Output in `output/precision/<timestamp>/`: CSVs and
`precision_report.pdf`; the viewer's **Precision** tab reads the same folder.

Particle by particle within one instrument, `tools/reproducibility.R` links
the replicates' particles (viewer tab **Multi-Run**): for one instrument by
file pickers or arguments, or for every instrument of the same design with
`Rscript tools/reproducibility.R --design design.csv` (plus an `image` column
for LDIR, which needs its image for coordinates), or from pipeline runs with
`Rscript tools/reproducibility.R --runs <run 1> <run 2> <run 3>` (no raw files
or LDIR image extraction; the backdrop is each run's instrument image). The
Multi-Run tab does the same from the viewer: select the runs under **New
comparison from pipeline runs** and press **Compare**; one result per instrument
is written to the reproducibility folder (`--out <folder>` on the command line),
named `<instrument>_<time>_<input folder>` (the last two folders the input files share),
and the first is opened. A remount may turn the
filter by any angle: the starting pose comes from the pipeline's landmark
search on the largest particles; the links use the pipeline's matcher with a
gate of 3x the positional error fitted to each pair of runs (10-75 µm), and
a link that would join two particles of the same run is skipped and counted.

**Comparing spectral libraries.** The same tool compares one scan identified
against different libraries: export the particle table once per library and
pass them as runs, e.g.

```bash
Rscript tools/reproducibility.R raman Raman_libraryA.csv Raman_libraryB.csv
```

Tables of one scan carry the same particle IDs at the same positions; the tool
recognises this and links the particles by ID (exact; a remounted filter is
linked by position as before). It reports, per particle and overall, whether
the libraries agree at family and at exact-polymer level, both over all
particles and over those both libraries identified above the instrument's
quality cutoff (Raman HQI 70), and how many each library identified only below
it. `reproducibility_crosstab.csv` and the Multi-Run tab show library A's
family against library B's (e.g. what B calls the particles A called PET);
runs are named after their files.

**Quality-cutoff sensitivity.** `Rscript tools/quality_sensitivity.R <run_dir>`
reruns matching, agreement and detection rates of a finished run with one
instrument's quality cutoff shifted at a time (±0.05; Raman ±5 HQI), with the
alignment and distance gates fixed, and writes
`07_diagnostics/quality_sensitivity.csv` (method and dataset A results in
[docs/validation.md](docs/validation.md#9-quality-cutoff-sensitivity)).

### PDF report

The **Summary** tab has a **Download PDF report** button that writes one
multi-page PDF containing:

| Page | Content |
|---|---|
| 1 | Title page — run ID, generation timestamp, particle scope, per-instrument counts |
| 2 | Material comparison bar chart for the selected family |
| 3 | Plastics by Instrument (family × device counts, with totals) |
| 4 | Material breakdown pie charts, 2×2 |
| 5 | Particle sizes: all instruments on one axis, with medians and their 95% intervals |
| 6 | Size statistics table (quality cutoff, above / below it, IQR) |
| 7+ | Alignment check (verdict, orientation, scale; each instrument's particles over the reference's), pair matrices (identified / detected, all particles and plastics), matching quality per pair (family agreement for every pair), why particles are not matched, particle groups (by polymer family), material concordance per pair, detection rates by size |
| then | Each instrument view — image with its particles overlaid (FTIR PerkinElmer, FTIR Bruker, Raman, LDIR) |
| then | Overlay — all instruments in the shared frame |
| appendix | Material concordance per instrument pair |

The alignment and agreement pages always cover the whole run, as the pipeline
matched it; the other pages follow the viewer's scope and filters.

The report is a **snapshot of what the viewer is currently showing**: the
Summary tab's scope toggle, the quality / size / material filters set on
each instrument tab, the pie display modes and the view rotations. Every figure
carries a caption recording the filters behind it, so a page lifted out of the
PDF still says what it is showing. Instruments with no data loaded are skipped.

Defaults are deliberately **inclusive**, so an untouched viewer reports the
whole population:

| Control | Default | Effect |
|---|---|---|
| Summary → *Particles included* | All particles in the run | Summary panels ignore the per-tab filters |
| Summary → material breakdown scope | **All particles** | Pies include non-plastics and unknowns, so the per-pie *n* equals the instrument's particle count |

The instrument tabs show what each instrument found, without match status:
filled points pass the instrument's quality cutoff (the pipeline matches only
those), open points are below it. How the instruments agree is shown in the
Overlay tab and in the Summary tab's agreement sections. Switch the breakdown
to *Plastics only* to restrict the pies to synthetic (± semi-synthetic) families.

Figures are the same ggplot objects the app renders and the tables come from the
same builders as the on-screen HTML (`report_plastics_table()` /
`report_size_stats_table()` in `shiny_app/global.R`), so the report cannot drift
from the viewer. Output is written with `grDevices::cairo_pdf()` — no pandoc or
LaTeX needed.

## Configuration

All parameters are in `R/00_config.R` (`make_config()`); every run records the
full set in `00_manifest/config_full.json`. Key settings:

```r
# Alignment anchors — off by default: alignment is purely geometric. On spiked
# lab samples they can narrow the Tier 2 anchor set to polymers every
# instrument identifies reliably; a filter is honoured only while it leaves
# >= align_min_anchor_count particles.
align_ftir_materials      = NULL   # e.g. c("PET", "Polypro") for spiked samples
align_raman_materials     = NULL   # e.g. c("Polyethylene terephtalate", "Polypropylene")
align_ldir_materials      = NULL
align_min_anchor_count    = 4      # below this, the material filter is dropped
align_raman_min_size_um   = 20     # Raman particles below this are excluded from alignment

# Quality thresholds
raman_hqi_threshold       = 70     # HQI cutoff for material agreement scoring
ftir_agreement_min_quality = 0.70  # FTIR AAU cutoff for agreement scoring
ldir_hqi_unknown_threshold = 0.85  # LDIR quality below this -> "unknown"
ldir_quality_threshold    = 0      # LDIR prefilter (0 = keep all)

# LDIR scan geometry — CRITICAL: must match actual scan area
ldir_scan_diameter_um     = 13000  # Physical extent of the LDIR scan area (µm)
                                   # Increase/decrease if ICP RMS > 100 µm in log

# Landmark alignment
landmark_min_size_um      = 100    # Particles >= this are landmark candidates
landmark_fiber_aspect_ratio = 3.0  # Fibers detected by this aspect ratio threshold
landmark_adaptive_size    = TRUE   # If < landmark_min_count particles clear the
                                   # absolute threshold, take the largest ones
                                   # instead — landmarks are conspicuous
                                   # relative to the sample, not in absolute µm
landmark_target_count     = 12     # How many to take in that fallback
landmark_min_size_floor_um = 30    # ...but never anything below this
landmark_min_pairs        = 5      # one-to-one landmark pairs needed to skip Tier 2

# Matching
match_dist_threshold_um   = 50     # Max distance for a valid spatial match (µm)
match_dist_threshold_ldir_um = 20  # ... for LDIR against the reference

# RANSAC
ransac_inlier_dist_um     = 200    # Inlier distance threshold (µm)
ransac_allow_mirror        = TRUE  # Also search mirrored poses (off for both FTIR types via
                                   # align_pose_limits; LDIR: off in Tier 2 only)
ftir_use_global_register  = TRUE   # Tier 2 also runs global registration
                                   # (rotation x scale sweep + translation
                                   # voting); the transform pairing more
                                   # particles wins
```

## Material families and the Raman spectral libraries

Every material name (FTIR, Raman, LDIR) is mapped to a **family** and a
**category** in `R/08b_material_map.R`. Upper/lower case, brackets and dashes
do not matter (`POLY(ETHYLENE TEREPHTHALATE)` = `Polyethylene terephthalate` → PET).

| Category | Families |
|---|---|
| Synthetic | PE, PP, PET (incl. PBT/polyester), PS, PVC, PA, PC, PMMA, PU, PTFE, ABS (incl. SAN/ASA), EVA, POM, Epoxy, Rubber, Acrylate (acrylic polymers incl. polyacrylonitrile), Other polymer (incl. PBAT), Mixed (blends of two families such as "PE/PP", and lumped classes such as LDIR's "Acrylates/Polyurethane/Varnish") |
| Semi-synthetic | Regenerated cellulose (rayon, viscose, lyocell, cellulose acetate and other cellulose derivatives) |
| Natural/Organic | Cellulose (native: "Cellulose", LDIR "Cellulosic", cotton), Protein (incl. LDIR "Polyamide (naturally occurring)"), Chitin, Natural |
| Additive/Pigment | Additive (PEG/surfactants, plasticisers, antioxidants, slip agents, flame retardants), Pigment (TiO₂, iron oxides, organic pigments, dyes) |
| Inorganic | Mineral (carbonates, silicates/clays, talc, quartz, sulfates), Inorganic |
| Other | Other compound (a known library substance that is none of the above) |

Notable rules: polyethylene glycol, polyethyleneimine and PEG/PPG surfactants are
**not** PE/PP; masterbatches count as their carrier polymer; acrylic *monomers*
are not Acrylate; a name with a polycarbonate, epoxy or urethane term is PC,
Epoxy or PU, never PET through "polyester" (also when the term is in another
"|" part of the name); urethanes are PU whatever their polyol; German library
names ("Polyamid", "Polystyrol", "PolyEthylen") are read as their English names;
chlorinated PE in every spelling is PE family (exact polymer CPE); PBAT is its own
polymer, not PET.

Every particle table carries both levels: `material_polymer` (the exact
polymer, with spelling variants of the same polymer unified, e.g. PET; grades
such as PBT, HDPE or chlorinated PE kept distinct) and `material_family`.

**Agreement tiers.** A matched pair is scored only when both identifications
pass their instrument's quality cutoff (FTIR AAU ≥ 0.70, Raman HQI ≥ 70, LDIR
≥ 0.85) and neither is "unknown". Scored pairs are *Exact* (same polymer),
*Family* (different polymers of the same family), *Filler/pigment* (one
instrument reports a plastic, the other a Mineral, Pigment or Additive — e.g.
Raman sees the TiO₂ or CaCO₃ compounded into a particle whose polymer FTIR
identifies), *Unresolved* (a name no family rule recognises, a reference
chemical on either side — "Other compound": the Raman libraries hold almost
no natural-fibre references, so natural particles take a chemical's spectrum —
a blend or lumped class ("Mixed") on either side, unless both sides give the
same one, or two different polymers in the "Other polymer" catch-all; flagged for
inspection) or
*Disagree*. **Primary agreement = family hit (Exact + Family); secondary =
exact polymer.** Rates are over resolved pairs; filler/pigment pairs are not a
family hit, because only one instrument confirms the polymer.

**Spectral-library index (optional).** The WITec Raman uses the S.T. Japan
libraries (L60002 Polymers & Additives, L60035 Microplastics, L60019 Inorganics,
...). Their entry listings (PDFs) are licensed and **must not be committed**: put
them in `spectral_libraries/` at the repository root, which is git-ignored. With
the `pdftools` package installed, the pipeline and the Shiny app parse them on
first use into `spectral_libraries/library_index.csv` (re-built when a PDF
changes). Names are then also matched against every synonym of their library
entry, so trade names resolve to their polymer (`LUPOLEN 6021 D` → PE), and
recognised non-plastic entries become `Inorganic` / `Other compound` instead of
`Unknown`. Without the folder, classification falls back to the name rules
alone. Set `spectral_library_dir` in the config to use another folder (or `NA`
to switch the index off).

## Known limitations

- **LDIR scan area**: `ldir_scan_diameter_um` defaults to 13,000 µm (13 mm filter). If the LDIR software scans a smaller or differently-shaped area, adjust this setting. The pipeline emits a WARN log when LDIR ICP RMS > 100 µm, which is the primary diagnostic for a mismatched scan area.

- **FTIR feret size**: The PerkinElmer Spotlight CSV does not export a dedicated Feret Max column. The pipeline uses `Major dim` as a proxy, which may overestimate actual Feret dimensions for non-convex particles.

- **Raman minimum size**: The Raman instrument detects particles down to ~1 µm, but FTIR resolution is typically ≥ 20 µm. Raman particles below 20 µm (`min_particle_size_um`) are therefore not matched; they stay in the aligned tables and the viewer.

- **Material name mapping**: FTIR, Raman, and LDIR use different spectral libraries with different naming conventions (e.g., FTIR "Polypro" ↔ Raman "Polypropylene (PP)" ↔ LDIR "Polypropylene"). The pipeline normalises common abbreviations and uses material family classification (see *Material families and the Raman spectral libraries*). Translate dataset-specific names in `inst/materials/<role>.csv` (see `tools/material_vocabulary.R` for the labels a run could not classify).

- **"Polyamide (naturally occurring)" from LDIR**: this label means biological polyamides (wool, silk, skin), not synthetic nylon. It is classified as Protein, so it agrees with a Raman or FTIR "Wool" / "Silk" / "Protein" at family level and disagrees with PA.

- **LDIR scan-circle radius**: on optical LDIR images without the analyzed overlay, the scan-circle detector overestimates the radius (~12% on a synthetic disk) and needs the circle to cover < 20% of the image; the radius sets the µm-per-pixel scale. Untested on real data with a visible circle. Prefer exporting the analyzed overlay (`<image>_analyzed.png`).

- **Raman image placement**: the WITec placement file (a `.txt` with Width, Height, X, Y next to the image, found by name or content) is used when present; rotated images are not supported.

- **Validation so far**: one reference filter with all four instruments (dataset A, mostly PET), a polycarbonate reference filter, the first field samples and synthetic data with known answers; see [docs/validation.md](docs/validation.md) and the open work in [docs/roadmap.md](docs/roadmap.md).

- **Single-filter assumption**: The pipeline assumes all instruments analysed the same physical filter. If scan areas differ significantly, the alignment may fail or produce a poor transform.

## Validation

[docs/validation.md](docs/validation.md): chance-match estimates, parameter
sensitivity, the LDIR join check and the synthetic end-to-end tests, with the
numbers for the example dataset. Re-run them with
`Rscript examples/validate_example_A.R`. The test suite (`Rscript run_tests.R`)
is described in [tests/README.md](tests/README.md).

## Citation

If you use this software, please cite it; see [CITATION.cff](CITATION.cff)
(GitHub shows a "Cite this repository" button). A Zenodo DOI follows with the
first archived release.

## Use of AI assistance

Nearly all of the code, tests and documentation (99.5% of current lines) were
written by an AI coding assistant (Anthropic's Claude, via Claude Code) under
the author's direction; the scientific choices, the data and the validation
are the author's. Where and how is
listed in [docs/ai_assistance.md](docs/ai_assistance.md).

## License

Code: [MIT License](LICENSE) © 2026 Kristof Moeller. Example data (`examples/dataset_A/`): [CC BY 4.0](examples/dataset_A/LICENSE).
