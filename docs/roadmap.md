# Roadmap and open questions

## Validation on more samples

The method is validated on one reference filter measured by all four
instruments (dataset A), a polycarbonate reference filter and the first field
samples (see [validation.md](validation.md)). Next:

- Field samples with their Clarity project file (`.sam`, stripped with
  `tools/strip_ldir_sam.py`), so that every LDIR row is placed at its own
  outline, with the file's own pixel size, instead of by the size-and-shape
  join. So far the `.sam` path has run on dataset A only (40 of 40 rows,
  5.000 µm/px, LDIR → Raman scale 1.0000); check that the file's pixel size
  and the analysis group are found as reliably on dense field scans.
- Field samples with unfiltered FTIR exports. A list already reduced to
  plastics in the instrument software is too short to fix the alignment
  against a dense Raman field (field sample A: 15 and 5 particles; both
  alignments reported as not determined).
- The alignment on image spots and the Lumos table-to-image fit work on one
  field sample (Faanui SW1L R4 A); check them on further Lumos scans.
- Further comparison filters, to repeat the chance-match null model, the
  parameter sensitivity and the detection rates per size class on each.
- The quality-cutoff sweep (`tools/quality_sensitivity.R`; method and dataset A
  results in [validation.md](validation.md#9-quality-cutoff-sensitivity)) on
  further filters, field samples in particular. On dataset A the FTIR (Bruker)
  results hinge on its AAU cutoff (20 Bruker–Raman pairs at 0.70, 4 at 0.75);
  check whether that holds for other Lumos scans before fixing its cutoff.

## Precision studies

- `tools/precision_study.R` compares particle counts (level A) and
  `tools/reproducibility.R --design` links particles within each instrument.
  Particle level across instruments (level B: which particles each instrument
  finds in how many replicates) still needs the pipeline's alignment between
  the instruments' replicates and a cross-instrument grouping.
- `tools/reproducibility.R` reads a segmented PerkinElmer scan one segment at
  a time from raw files; from pipeline runs (`--runs`) it uses the stitched
  table.

## Open questions on identification

To be settled with the analysts who run the instruments, not in code:

- **Natural-material references for Raman (for the Raman analysts).** On
  field sample A, FTIR and LDIR identify most particles as cellulose, protein,
  natural polyamide or chitin; Raman reports reference chemicals instead
  (79 of 108 FTIR-Raman pairs: p-diaminobenzene 17, rutin 11,
  1,5-pentanediol 10, essential oils, esters, paraffins) at a median HQI of 84,
  higher than its cellulose hits, so the HQI cutoff does not remove them. The
  nine S.T. Japan libraries (21 105 entries, ~10 700 substances) hold almost no
  natural-fibre references: one cotton, ~12 native celluloses (the other 120
  cellulose entries are derivatives), two chitin, no wool, silk, keratin,
  linen, hemp, jute or lignin. Where a reference exists Raman finds it (all 5
  Raman cellulose hits agree with FTIR). Since this change such hits count as
  unresolved, not as disagreements (field sample A: family agreement 26%
  (13-45%) of 27 resolved pairs instead of 7% of 107; 81 unresolved). The fix
  belongs on the instrument side: search only the relevant libraries
  (L60035 microplastics and related compounds plus natural materials) and/or
  add references measured in-house -- cotton, wool, viscose, native cellulose,
  chitin, and biofilm or plankton material from the sampling sites.
  Also to check: tin(II) chloride (from the inorganics library) is the Raman
  hit for 5 cellulose/protein particles and still counts as a disagreement.
- **PET vs PC.** On the polycarbonate reference filter, FTIR (PerkinElmer)
  calls 8 particles PET where Raman and LDIR call them PC. Checked
  (2026-11-30, `Comparistic2026_PC_A_Kev_260401.csv`): the raw labels
  (`identification_raw`) of all 11 PerkinElmer particles classified PET are
  "PET" (Group "PET", best library spectrum "PET6"); none contains
  "polyester" or "carbonate". The PET calls are the instrument's own result,
  not an artefact of the family map, which is unchanged. Remaining question
  for the instrument side: why the PerkinElmer library search prefers the
  PET6 spectrum for these PC particles (spectral similarity of the two
  polymers' ester/carbonate C=O bands, library coverage, score threshold).
- **File naming** across the instruments, so that the files of one filter are
  recognisable as such.

## Temporary

- Segmented PerkinElmer exports are stitched automatically
  (`R/ftir_segments.R`, called at the start of `run_pipeline()`;
  `tools/stitch_ftir_segments.R`; `tests/testthat/test-ftir-segments.R`).
  Remove these once the Spotlight software update exports one table and one
  image per scan; the placement file reader (`read_ftir_image_metadata()`)
  can stay.

## Release

- Zenodo deposit with a DOI; complete the citation metadata (`CITATION.cff`,
  `.zenodo.json`) and add the method paper once published.
- Re-record the package versions (`renv.lock`) and the Python versions
  (`inst/python/requirements.txt`) of the analysis environment.
