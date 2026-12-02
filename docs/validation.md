# Validation

What has been checked, how, and with which result. Every number below can be
regenerated: the real-data numbers with `Rscript examples/validate_example_A.R`
(and `Rscript examples/run_example_A.R`), the synthetic ones with the test
suite (`Rscript run_tests.R`).

Data: **dataset A** (`examples/dataset_A`) — one filter measured with all four
instruments: FTIR PerkinElmer Spotlight (33 particles), FTIR Bruker LUMOS (42),
WITec Raman (43), Agilent 8700 LDIR (40). Almost all particles are PET, so
dataset A tests geometry well and material agreement only weakly. Plus
synthetic data with known answers, and the Raman file of a field sample
(Faanui SW1L R4 B, 14,562 particles) for the Raman image placement.

## 1. Alignment

Every instrument is aligned into the Raman frame by a similarity transform
(rotation, uniform scale, translation, scale within 0.8-1.25): landmarks
(large particles and fibres), else RANSAC / global registration on the
quality-passing plastics, then ICP. (Without Raman the frame
is FTIR (PerkinElmer), else FTIR (Bruker); the numbers below are all for the
Raman frame.)

**Dataset A**

| Pair | rotation | scale | tier used |
|---|---|---|---|
| FTIR (PerkinElmer) → Raman | −178.69° | 0.9965 | landmarks (18 pairs; 0.33 expected by chance) |
| FTIR (Bruker) → Raman | +1.61° | 1.0020 | landmarks (16; 0.28) |
| LDIR → Raman | −178.46° | 1.0000 | landmarks (19; 0.32) |

Without a transform no FTIR particle matches its Raman partner (0 pairs): the
instruments' frames differ by ~180° and millimetres of offset. ICP then
refines the landmark transform.

The FTIR (Bruker) image (`FTIR_bruker_image.png`) is placed from its OPUS
values (`FTIR_bruker_image.txt`: pixel size, stage position and size from
the OPUS Bitmap block; the map origin X/Y is the lower-left corner of the OPUS
measurement-area annotation, centre minus half the size, our reading of the
annotation rather than a value OPUS labels as map origin). The Bruker table is
then fitted to its image, close to identity (x' = 0.9992 x + 8.0 µm,
y' = 1.0006 y + 29.3 µm; 38 of 42 particles on an image spot): the offsets
absorb the 5 / 32 µm by which the annotation origin differs from the origin
the particles fit best.

The LDIR scale is 1.0000: LDIR's pixel size comes from its Clarity project
file (5.000 µm/px, from the file's own particle areas), and the alignment
confirms it to 10⁻⁵. Calibrating the analysed overlay so its blob areas sum
to the Excel areas instead gives 4.816 µm/px, which the alignment would have
to absorb as a 3.8% scale; that calibration is used only without a `.sam`
(a < 5% size discrepancy is accepted for LDIR).

**Stability** (`tools/validation.R`, one parameter changed at a time, every
pair re-aligned): landmark tier on/off (forcing RANSAC vs global
registration), landmark size 50–200 µm, Raman size filter 10–40 µm, TPS
on/off, RANSAC inlier distance 100–300 µm with Tier 2 forced. **Every variant
keeps 100% of the baseline pairs** (33 / 20 / 32). Different coarse starts
(landmark vs RANSAC; coarse rotations differing by up to 0.5°) converge to the same final
transform after ICP. (Tier 2 with the default geometric anchors, i.e. no
material anchor filter.)

**Synthetic** (`tests/testthat/test-pipeline-synthetic.R`): 120 particles in
the Raman frame; FTIR (PerkinElmer) rotated 178° and scaled 0.997, written in
millimetres, with 4 particles 20 mm outside the field; FTIR (Bruker) rotated
3° with image-style (downward) y; LDIR rotated −90° and scaled 1.03. Recovered:
rotations within 0.2°, scales within 0.2% (LDIR 0.5%); every matched pair is a
true correspondence (100 of 100 per instrument).

**Every instrument combination** (`test-pipeline-synthetic.R`): the same
synthetic filter run with each of the 11 combinations of two to four
instruments. In every run each instrument is paired with the reference and
every true correspondence is found. Without Raman, LDIR particles outside the
reference instrument's field can pair by chance at the 150 µm LDIR gate: one
chance pair in each of the three runs where LDIR is aligned to an FTIR, as
expected at this density. Raman covers the whole synthetic field, so with
Raman there are no such particles.

## 2. Matching and chance matches

Only particles that pass their instrument's quality cutoff are matched (FTIR
AAU ≥ 0.70, Raman HQI ≥ 70, LDIR ≥ 0.85, the cutoffs of the agreement
scoring) and whose Feret max is at least 20 µm, the common detection limit;
a pair whose Feret max differ by more than 5× is not made. Matching is
one-to-one (Hungarian) within a distance gate: 50 µm, and for LDIR against
the reference 3σ of the LDIR positional error fitted to that run's alignment
(within 10–50 µm; 20 µm without a fit), wider for large particles (0.15 ×
major axis). The fit uses the nearest-neighbour distances (a true-pair peak
with a 2-D normal error plus chance neighbours at the reference density):
σ = 7.7 µm on dataset A (gate 23 µm), 7.3 µm on field sample A with the
image-blob join, and 3.0 µm with the LDIR software's analysed image (gate
10 µm). A pair of two aligned instruments (neither the
reference) carries both alignment errors and takes the wider gate, 50 µm. The cost is the centre distance in µm plus unitless size
and shape terms (0.3·|ln area ratio| + 0.3·|ln Feret ratio| + 0.1·relative
aspect-ratio difference) that add less than 1.5 µm even for a tenfold size
difference: **matching is effectively by distance**, with size and shape only
breaking near-ties. For the paper (Methods):

> Instruments were aligned by a similarity transform found from large
> particles (≥ 100 µm) and fibres, accepted when the landmark pairs exceeded
> the number expected by chance at the landmark density (Poisson p < 10⁻⁸);
> otherwise from the plastic particles passing each instrument's quality
> threshold, followed by iterative-closest-point refinement. Only particles
> passing their instrument's quality threshold (FTIR AAU ≥ 0.70, Raman HQI
> ≥ 70, LDIR ≥ 0.85) and at least 20 µm in Feret diameter were paired,
> excluding pairs whose Feret diameters differed by more than a factor of 5, one-to-one with the Hungarian algorithm,
> minimising the summed centre-to-centre distance within a 50 µm gate (for
> LDIR, three times its positional error fitted to each alignment, 10–50 µm). An alignment was used only when its anchor pairs exceeded what the
> pose search finds by chance (p < 0.01). Size and shape enter the cost only as small
> tie-breaking terms (< 1.5 µm equivalent), so pairing is by position, not by
> identification. For each instrument pair, the number of pairs expected by
> chance was estimated from the density of the reference particles within the
> gate and reported with the results.

**Dataset A**

| Pair | matched | distance median / p90 / max (µm) |
|---|---|---|
| FTIR (PerkinElmer)–Raman | 33 | 8.7 / 42.8 / 112.0 |
| FTIR (Bruker)–Raman | 20 | 17.3 / 44.3 / 56.2 |
| LDIR–Raman | 32 | 9.2 / 44.2 / 112.9 |
| LDIR–FTIR (PerkinElmer) | 31 | 6.4 / 10.8 / 20.9 |
| FTIR (Bruker)–FTIR (PerkinElmer) | 17 | 20.4 / 40.6 / 55.0 |
| FTIR (Bruker)–LDIR | 19 | 19.4 / 50.5 / 54.1 |

(Distances above the base gate are large particles: the gate widens to
0.15 × their major axis, and the extent rule pairs two particles of similar
size when one centre lies within the other particle, 0.5 × the larger major
axis. The extent rule gives 2 of the 33 PerkinElmer–Raman pairs, 2 of the 20
Bruker–Raman and 3 of the 32 LDIR–Raman pairs, up to 113 µm apart.)

**How many of these could be chance?** The aligned source cloud is displaced
so that true correspondences are destroyed while density and overlap are kept,
and re-matched (200 displacements each): a random rotation about the Raman
centroid (excluding rotations that move the median particle by less than two
gates), a toroidal shift of at least two gates, and the Poisson estimate
n·(1 − e^(−ρπr²)).

| Pair | observed | chance: rotation / shift / Poisson | chance share |
|---|---|---|---|
| FTIR (PerkinElmer)–Raman, 50 µm | 33 | 1.7 / 1.0 / 0.5 | 5.2% |
| FTIR (Bruker)–Raman, 50 µm | 20 | 0.9 / 0.6 / 0.4 | 4.4% |
| LDIR–Raman, 20 µm | 32 | 1.7 / 0.8 / 0.1 | 5.2% |

(Means of 200 displacements. The rotation null is larger than the Poisson
estimate because the extent rule also pairs displaced large particles.)

The chance share is the largest null estimate over the observed count: an
upper bound on the fraction of pairs that a random arrangement would also
produce at this gate. It grows with particle density and gate, so it must be
re-estimated for denser samples -- every run now does (see Field samples).

**Gate sensitivity** (alignment fixed), from half to twice the gate: FTIR
(PerkinElmer) 33 pairs and LDIR 32 at every gate (100% of the baseline pairs
kept); FTIR (Bruker) 19–22 (95% kept at half the gate: its pairs sit
further apart, median 17.3 µm).

**Pair confidence and detection rates.** The positional-error fit also gives
each pair its probability of being the true partner (`p_true`): the 2-D
normal density at the pair's distance against the chance nearest-neighbour
density at the reference density, weighted by the share of true pairs that
the reference density implies (of the particles without a true partner, the
share with a chance neighbour inside the fit window). The mixing weight of
the fit is not used for this: where the error is not normal (large particles,
whose centres differ between instruments) it counts distant true pairs as
chance. On dataset A the expected wrong pairs, Σ(1 − p_true), are 0.26 / 0.48
/ 0.06 (FTIR PerkinElmer, FTIR Bruker, LDIR with Raman), below the chance
estimate of 0.6 / 0.5 / 0.1 pairs. The synthetic field sample (`test-pipeline-field.R`) checks that
Σ(1 − p_true) stays within 3 of the actual number of wrong pairs. Detection rates
(`07_diagnostics/detection_rates.csv`) give, per instrument pair and
direction, the share of one instrument's particles that the other also found,
by size class, with Wilson 95% intervals. A particle counts only inside the
area the other instrument covered: its image (`00_manifest/images.json`),
mapped into the shared frame with that instrument's transform (an affine map
recovered from its own particles; residual 0.0 µm on dataset A). LDIR scans
a circle, the filter (`ldir_scan_diameter_um`, 13 mm), about its image origin:
its area is that circle clipped to its image, since the corners of an image
showing the whole field lie outside the scan and a particle there would count
as an LDIR miss (up to 1 − π/4 ≈ 21% of the image). The configured diameter is
used, not the detected circle, which runs ~12% large. On dataset A the 4.8 mm
LDIR overlay lies inside the circle and keeps its rectangle. The convex
hull of the other's particles stands in only when it has no image, or an image
placed from the particle extent (provenance `particle_extent_approx`); the
column `found_by_area` says which. On a sparse filter the hull is much smaller
than the scan and drops real misses (dataset A: LDIR A19, 130 µm PET, inside the
Raman image but outside the Raman particles' hull). Dataset A, all sizes, every instrument's area from
its image: LDIR identifies 84% (70–93%) of the 38 Raman particles in its area,
Raman 100% (89–100%) of the 32 LDIR particles; FTIR (PerkinElmer) 92% (78–97%)
of 36 Raman particles, Raman 100% (90–100%) of 33 PerkinElmer particles;
FTIR (Bruker) 53% (37–68%) of 38 Raman particles, Raman 80% (61–91%) of 25
Bruker particles.

## 3. LDIR positions

LDIR exports no coordinates. With the Clarity project file (`.sam`) next to
the LDIR table, each Excel row is placed exactly at its own outline: the file
stores every particle's ID and outline, and its areas give the pixel size
(`R/ldir_sam.R`); the LDIR image only gives the frame. Without it, the
pipeline analyses the LDIR image and attaches each row to an image particle
by size and shape.
Each run checks the join against Raman (`R/ldir_join_check.R`): for each LDIR
particle matched to Raman, the LDIR table's size and family are compared with
the Raman partner's, against the same with the LDIR rows randomly re-assigned
(1000 permutations).

Dataset A uses its `.sam` (`LDIR_data.sam`, the particle records stripped
from the 172 MB project file): all 40 rows placed at their own outline, at
5.000 µm/px for every particle. Against it, the size/shape join
alone puts 33 of the 40 rows on the right particle. Manual corrections of the
join are no longer supported: the file the dataset carried corrected 7 rows but
exchanged 9 that the join had right (A6/A7, A19/A29, A20/A28, A37/A38/A39);
the `.sam` is the exact source.

Join check on dataset A (32 pairs): size Spearman **0.99** (random join 0.01,
95th percentile 0.27; p < 0.001, 1000 permutations), circularity Spearman 0.85
(random 0.00, 95th percentile 0.29; p < 0.001). The family statistic is not
informative here (100% vs 100% for a random join — the sample is almost all PET). The size
statistic is biased upward because the matcher slightly prefers similar sizes;
the null keeps the matched positions, so the bias does not make a random join
look correct.

Synthetic check (`test-validation-tools.R`): a correct join is significant on
both statistics, a scrambled one on neither.

## 4. Material agreement

Scored only for pairs where both identifications pass their instrument's
cutoff (FTIR AAU ≥ 0.70, Raman HQI ≥ 70, LDIR ≥ 0.85) and neither is unknown.
Primary = family agreement, secondary = exact polymer.

| Pair | matched | excluded (quality) | scored | Exact / Family / Filler / Unresolved / Disagree |
|---|---|---|---|---|
| FTIR (PerkinElmer)–Raman | 33 | 0 | 33 | 33 / 0 / 0 / 0 / 0 |
| FTIR (Bruker)–Raman | 20 | 0 (16 FTIR particles below 0.70 not matched) | 20 | 20 / 0 / 0 / 0 / 0 |
| LDIR–Raman | 32 | 0 (8 LDIR particles below 0.85 not matched) | 32 | 32 / 0 / 0 / 0 / 0 |

Triplets (Raman particles matched by FTIR PerkinElmer and LDIR): 31, all
full agreement.

These rates say little about the method's discrimination: dataset A is one
polymer. The synthetic run checks the scoring itself: designed family-only
differences, disagreements, low-quality and unidentified particles are all
counted exactly (`test-pipeline-synthetic.R`).

## 5. Field samples

A field-sample filter is dense: the Raman file of Faanui SW1L R4 B has
14 562 particles on a 13 mm filter (2 960 with HQI ≥ 70). With all particles,
every LDIR particle has a chance Raman partner within 150 µm (> 99.9%), every
pose of a coarse search scores alike, and pairing measures nothing; a first
four-instrument run of sample A (12 513 Raman particles) gave a physically
implausible LDIR pose (scale 0.79), 0% family agreement on every pair and an
LDIR join check no better than random. Hence the quality filter before
matching, the tighter gates, Tier 2 anchors on quality-passing plastics, the
significance criterion for landmarks, and the chance check in every run.

Test with known truth: an LDIR table derived from the sample B Raman
particles ≥ 50 µm (1 243, rotated −90°, scale 1.03, 5 µm noise). Landmarks:
227 pairs against 4.7 expected by chance. LDIR–Raman at the 75 µm gate: 579
pairs, of which 345 (60%) wrong -- the LDIR particles whose true partner is
below HQI 70 pair with another particle -- and the run's chance estimate said
61%. Wrong pairs sit at a median 50 µm, true ones at 8 µm: within 25 µm 9%
of the pairs are wrong, within 15 µm 2%. On field samples the LDIR gate
therefore has to follow the positional accuracy actually achieved; the
chance estimate says per run whether the pairs can be interpreted.

Field sample A (Faanui SW1L R4 A; 12 513 Raman particles, 2 387 with
HQI ≥ 70; LDIR 1 409, 463 with quality ≥ 0.85). LDIR landmarks: 26 pairs
against 0.9 expected by chance (p = 2e-28); ICP residual 10.5 µm. At the
75 µm gate 170 LDIR–Raman pairs: 68 within 10 µm, 92 within 15 µm, then a
flat tail. The positional-error fit gives σ = 7.3 µm and ~100 true pairs;
expected share of wrong pairs 41% at 75 µm, 23% at 50 µm, 5% at 20 µm, 3% at
15 µm. Hence an LDIR gate of about 3σ, now set per run (with the analysed
LDIR image σ = 3.0 µm and the gate 10 µm). Within 15 µm the sizes agree (Spearman
0.56, tail 0.28) but the identities do not: LDIR says cellulose / natural
polyamide / chitin, Raman (HQI 70–98) tin(II) chloride, p-diaminobenzene,
rutin and similar -- a question for the libraries, not the matching.
Both FTIR exports had been filtered to plastics in the instrument software
(15 and 5 particles in a 3.5 mm patch); against 2 387 Raman particles that
cannot fix a pose (PerkinElmer came out mirrored, the two Bruker searches
disagreed by 140°), and the pose check now reports such an alignment as not
determined.
Exported again with all six PerkinElmer segments unfiltered (495
particles, stitched): FTIR–Raman landmarks 35 pairs against 1.1 expected by
chance (p = 4e-40), rotation 175.6°, scale 1.002, ICP RMS 18 µm, σ = 12.4 µm.
At the fixed 50 µm gate 39% of the 108 pairs were expected by chance; hence
the per-run gate (3σ ≈ 37 µm) for FTIR when the fixed gate lets in more than
20% chance pairs. Not always: on a sparse filter such as dataset A, with about
2% chance pairs at 50 µm (`chance_pairs.csv`), a 3σ gate would drop true pairs
that lie a little further apart. Family agreement 7%:
79 of the 108 Raman partners are non-polymer library compounds where FTIR
reports cellulose or protein, also among the pairs with p_true ≥ 0.9.
The nine Raman libraries hold almost no natural-fibre references (one cotton,
~12 native celluloses, two chitin; no wool, silk, linen or lignin), so such
hits now count as unresolved: family agreement 26% (13–45%) of 27 resolved
pairs, 81 unresolved.

## 6. Images

- **FTIR image** placement by registering the particles visible in the image
  to the table: dataset A, 2.0 µm/px.
- **Raman image** from the WITec placement file (`<image>.txt`): on the field
  sample Faanui SW1L R4 B (14,562 particles), with X/Y read as the top-left
  corner in the stage frame, all particles lie on the image and the image
  brightness at the particle positions peaks at zero offset and exactly scale
  1.00 (it halves at ±1% scale); every other reading puts 0–22% of particles
  on the image. The auto-calibration (without the file) found no confident fit
  on this sample.
- **LDIR**: see Known limitations.

## 7. Reproducibility

Two runs of the same input give byte-identical output folders apart from
timestamps, the run's own path and PDF creation dates
(`test-pipeline-synthetic.R`). The aligners use fixed seeds and restore the
caller's random-number state. Each run records its full configuration, R
session, package versions, input files (with MD5) and git commit
(`00_manifest/`). The dataset A results are pinned by a regression test.

## 8. Size agreement

Pairs are found by position; size enters matching only as a coarse limit
(pairs whose Feret max differ by more than a factor `match_max_size_ratio`
= 5 are never matched). So the sizes two instruments report for the same
particle can be compared on the matched pairs (`R/size_agreement.R`,
`07_diagnostics/size_agreement.csv`, one Bland-Altman plot per pair in
`07_diagnostics/plots/`, the report and `all_diagnostics.pdf`).

**Method.** Primary pairs (`pair_type == "primary"`) of every
`matched_<a>_<b>` table whose alignment is determined. Size metrics: Feret
max (µm) and, where both instruments report an area, the circle-equivalent
diameter √(4·area/π). Per pair, metric and size class (20–50, 50–100,
100–200, > 200 µm by the geometric mean of the pair's two sizes, as the
detection rates' `DETECTION_SIZE_BREAKS`) and over all sizes:

- **Bland-Altman on the log ratio** d = log(size_a / size_b) (Bland & Altman
  1999): geometric mean ratio GMR = exp(mean d) with its 95% t interval;
  95% limits of agreement exp(mean d ± 1.96 SD d), as ratios. Size errors are
  multiplicative, so the log scale makes the spread independent of size.
- **Proportional bias**: least-squares slope of d on the mean of the two log
  sizes, with its 95% interval and p. A slope ≠ 0 means the ratio changes
  with particle size.
- **Lin's concordance correlation coefficient** (Lin 1989) on the log sizes,
  with a 95% percentile bootstrap interval (2000 resamples, fixed seed; the
  caller's random-number stream is left as it was). Pearson and Spearman
  correlations are not used: they measure association, not agreement.
- Classes with fewer than 3 pairs report n only.

**Truncation.** Because no pair with a Feret ratio above 5 can be matched,
log ratios beyond ± log 5 never occur and the limits of agreement are
truncated by this limit (narrower than for the unselected particles). The
limit is written to the output (`max_size_ratio`, `note`) and drawn in the
plots. Large particles paired by the extent rule are limited further, to a
ratio of 2 (`match_extent_max_size_ratio`).

**Synthetic check** (`test-size-agreement.R`): 4000 pairs with a true ratio
of 1.10 and independent log-normal noise (SD 0.10 per instrument) recover the
GMR within 1%, the SD of the log ratio and both limits of agreement within
2–3%, no proportional bias, and the expected CCC; a size-dependent ratio is
detected as proportional bias; repeated runs give identical results.

**Dataset A** (Feret max, all sizes; first instrument / second):

| Pair | n | GMR (95% CI) | 95% LoA | Prop. bias slope (95% CI) | CCC log (95% CI) |
|---|---|---|---|---|---|
| FTIR (PerkinElmer) / Raman | 33 | 1.17 (1.11–1.23) | 0.88–1.55 | 0.03 (−0.05 to 0.11) | 0.95 (0.90–0.98) |
| FTIR (Bruker) / Raman | 20 | 0.71 (0.61–0.84) | 0.36–1.40 | −0.25 (−0.56 to 0.07) | 0.66 (0.40–0.82) |
| LDIR / Raman | 32 | 1.05 (1.00–1.10) | 0.80–1.38 | 0.03 (−0.05 to 0.11) | 0.97 (0.93–0.99) |
| LDIR / FTIR (PerkinElmer) | 31 | 0.90 (0.87–0.94) | 0.73–1.11 | 0.01 (−0.06 to 0.07) | 0.97 (0.94–0.99) |
| FTIR (Bruker) / FTIR (PerkinElmer) | 17 | 0.62 (0.55–0.70) | 0.40–0.97 | 0.12 (−0.14 to 0.38) | 0.59 (0.39–0.72) |
| FTIR (Bruker) / LDIR | 19 | 0.71 (0.62–0.81) | 0.42–1.20 | −0.13 (−0.38 to 0.13) | 0.72 (0.51–0.85) |

PerkinElmer, LDIR and Raman agree within about 20% on average (CCC ≥ 0.95);
the Bruker FTIR reports Feret max about 30–40% smaller than the other three,
with wider limits. The pinned values are part of the dataset A regression
fingerprint.

References:

- Bland JM, Altman DG (1999). Measuring agreement in method comparison
  studies. *Statistical Methods in Medical Research* 8:135–160.
  doi:[10.1177/096228029900800204](https://doi.org/10.1177/096228029900800204)
- Lin LI-K (1989). A concordance correlation coefficient to evaluate
  reproducibility. *Biometrics* 45:255–268.
  doi:[10.2307/2532051](https://doi.org/10.2307/2532051)

## 9. Quality-cutoff sensitivity

How much do the agreement and detection results depend on where each
instrument's quality cutoff is set? `tools/quality_sensitivity.R` reruns
matching, agreement scoring and detection rates of a finished run with one
instrument's cutoff shifted at a time, by −0.05 and +0.05 on the 0–1 scales
(FTIR AAU, LDIR quality) and by −5 and +5 HQI for Raman, a one-at-a-time
threshold sensitivity after Morera-Gómez et al. (2025). The default run is not
changed.

- **Alignment and gate fixed**: the run's aligned coordinates
  (`04_alignment/aligned_<role>.csv`) and each pair's distance gate
  (`07_diagnostics/chance_pairs.csv`); only pairs whose alignment is
  determined. Only the cutoff moves.
- **One instrument at a time**: both FTIRs share one cutoff key, so the
  shift is applied to that instrument's quality values (q − d ≥ c is
  q ≥ c + d). LDIR particles below the cutoff are relabelled "unknown" at
  ingest; the tool reapplies that at the shifted cutoff from
  `identification_raw`.
- **Check**: the unshifted baseline reproduces the run's pairs and logs it
  (dataset A: 33 / 20 / 32 / 31 / 17 / 19).
- Output `07_diagnostics/quality_sensitivity.csv`: per scenario and pair the
  pairs, scored pairs, family (Exact + Family) and exact agreement, and the
  identified detection rate both ways.

`Rscript tools/quality_sensitivity.R <run_dir> [out.csv]`

**Dataset A.** Agreement is 100% in every scenario, also with the particles
LDIR identifies at 0.80–0.85. Raman ±5 HQI and FTIR PerkinElmer ±0.05 change nothing. The FTIR Bruker
cutoff dominates: its AAU scores lie mostly between 0.70 and 0.75, so at 0.75
only 4 Bruker–Raman pairs remain (20 at 0.70, 29 at 0.65), and the share of
the 38 Raman particles in the Bruker image that Bruker identifies falls from
53% to 11% (74% at 0.65).
Bruker detection and agreement numbers are therefore conditional on that
cutoff.

| Shifted | Cutoff | FTIR Bruker–Raman pairs | Raman found by Bruker | LDIR–Raman pairs | LDIR–Raman family agreement |
|---|---|---|---|---|---|
| none | — | 20 | 53% | 32 | 100% |
| FTIR Bruker | 0.65 / 0.75 | 29 / 4 | 74% / 11% | 32 / 32 | 100% / 100% |
| LDIR | 0.80 / 0.90 | 20 / 20 | 53% / 53% | 33 / 31 | 100% / 100% |
| Raman | 65 / 75 | 20 / 20 | 53% / 53% | 32 / 32 | 100% / 100% |

Reference: Morera-Gómez Y. et al. (2025), *Atmospheric Pollution Research*.
doi:[10.1016/j.apr.2025.102715](https://doi.org/10.1016/j.apr.2025.102715)

## Known limitations

- **One real lab dataset**, essentially single-polymer; field samples are
  dense; each run reports its chance-pair share and positional error σ, and
  warns when the gate is well below 3σ.
- **LDIR scan circle**: the detector overestimates the circle radius (~12% on
  a synthetic disk) and only works when the circle covers < 20% of the
  image; the radius sets µm/px on optical LDIR images without a `.sam`.
  Dataset A takes its scale from its `.sam`, so its results are unaffected.
  Not yet tested on a real image with a visible circle.
- **Raman spectral-library index** (trade-name resolution) is used when the
  licensed library listings are present and recorded in the manifest; not
  part of the public deposit.
