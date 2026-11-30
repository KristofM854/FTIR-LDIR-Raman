# Material family classification (R/08b_material_map.R).
#
# The family rules were rebuilt against the full S.T. Japan Raman library
# listings (L600xx). Those listings are licensed and git-ignored, so nothing
# here reads them: the names below are the cases that went wrong before (PEG
# counted as PE, "POLY(ETHYLENE TEREPHTHALATE)" unrecognised, nylon matched by
# "STEARAMIDE", ...) plus the instrument names the pipeline already relied on,
# and the library index is exercised with a small synthetic one.

sys.source(file.path(REPO_ROOT, "R", "08b_material_map.R"), envir = globalenv())

fam <- function(x, index = NULL) classify_family_vec(x, index = index)

test_that("instrument names used so far keep their family", {
  expect_identical(
    fam(c("Polyethylene terephtalate (PET)", "PET", "Polypro",
          "Polypropylene (PP) Lab bench", "Polypropylene", "Polycarbonate (PC)",
          "Nylon 12", "HDPE", "LDPE", "Polystyrene", "PVC", "Cellulose acetate",
          "Polyamide (naturally occurring)", "Polyurethane", "PTFE")),
    c("PET", "PET", "PP", "PP", "PP", "PC", "PA", "PE", "PE", "PS", "PVC",
      "Regenerated cellulose", "Protein", "PU", "PTFE"))
  # Native cellulose is natural, its derivatives semi-synthetic; LDIR's
  # natural polyamide is protein (AUDIT M-09)
  expect_identical(fam(c("Cellulose", "Cellulosic", "Cotton", "Viscose", "Wool")),
                   c("Cellulose", "Cellulose", "Cellulose", "Regenerated cellulose", "Protein"))
  expect_identical(classify_category_vec(c("Cellulose", "Regenerated cellulose", "Protein")),
                   c("Natural/Organic", "Semi-synthetic", "Natural/Organic"))
  expect_identical(score_tiered_agreement_vec(
    c("Polyamide (naturally occurring)", "Polyamide (naturally occurring)", "Cellulosic"),
    c("Wool", "Polyamide (PA)", "Cellulose")), c("Family", "Disagree", "Family"))
})

test_that("PC filter: PerkinElmer's own PET and Polycarbonate labels keep their families", {
  # Polycarbonate reference filter (Comparistic2026_PC_A, PerkinElmer): the
  # 11 particles classified PET carry Group "PET" (library spectrum "PET6"),
  # the rest "Polycarbonate" (spectra "PC1".."PC5"). The PET calls come from
  # the instrument, not from the family map (docs/roadmap.md, "PET vs PC").
  expect_identical(fam(c("PET", "Polycarbonate")), c("PET", "PC"))
  expect_identical(canonical_polymer_vec(c("PET", "Polycarbonate")), c("PET", "PC"))
  expect_identical(score_tiered_agreement_vec("PET", "Polycarbonate (PC)"), "Disagree")
  # A plain "Polyester" label is counted as PET
  expect_identical(fam(c("Polyester", "POLYESTER", "polyester")), rep("PET", 3))
  # ... but an epoxy polyester is not, however it is spaced
  expect_identical(fam(c("Epoxypolyester", "Epoxy polyester", "EPOXY POLYESTER",
                         "Epoxy-polyester", "Epoxy - polyester", "Hybrid epoxy polyester",
                         "Epoxy polyester powder coating", "Polyester epoxy hybrid",
                         "Polyester-epoxy", "Polyesterepoxy")),
                   rep("Epoxy", 10))
})

test_that("PC terms win over the generic polyester rule; PET, PETG, PBT unchanged", {
  # Polyester carbonates (PEC) and names with both a PC term and "polyester",
  # whichever comes first, are PC
  expect_identical(
    fam(c("Polyester carbonate", "Poly(ester carbonate)", "POLY(ESTER CARBONATE)",
          "Polyestercarbonate", "Polyester-carbonate", "Polycarbonate polyester",
          "Poly carbonate")),
    rep("PC", 7))
  # ... a blend of the two is neither (see the Mixed test)
  expect_identical(fam("Polyester / polycarbonate blend"), "Mixed")
  # A mineral carbonate is not a PC term: a filled polyester stays PET
  expect_identical(fam("Polyester, calcium carbonate filled"), "PET")
  expect_identical(fam(c("Unsaturated polyester", "Polyester resin")), c("PET", "PET"))
  # The terephthalate polyesters keep their family and canonical polymer
  pet <- c("PET", "PETG", "PBT", "Polybutylene terephthalate", "Polyethylene terephthalate",
           "Poly(ethylene terephthalate)", "Polyethylene terephtalate (PET)")
  expect_identical(fam(pet), rep("PET", length(pet)))
  expect_identical(canonical_polymer_vec(pet), c("PET", "PETG", "PBT", "PBT", "PET", "PET", "PET"))
  # Carbonates of other polymers are not PC
  expect_false(any(fam(c("Polypropylene carbonate", "Calcium carbonate")) %in% c("PC", "PET")))
  expect_identical(score_tiered_agreement_vec("Poly(ester carbonate)", "Polycarbonate (PC)"),
                   "Family")
})

test_that("audit: rule order does not move a polymer into another family", {
  # Urethanes are PU, whatever their polyol (were PET / PC / Other polymer)
  expect_identical(
    fam(c("Polyester urethane", "Polyester-based polyurethane", "Polyether urethane",
          "Polycarbonate polyurethane", "Polyester polyurethane", "Thermoplastic polyurethane (TPU)")),
    rep("PU", 6))
  # ethyl urethane (ethyl carbamate) is a small molecule
  expect_false(fam("Ethyl urethane") %in% "PU")
  # German library names (were Other polymer, or PP for the glycol / oxide)
  expect_identical(
    fam(c("PolyEthylen", "Polypropylen", "Polystyrol", "Polyvinylchlorid", "Polyamid",
          "Polycarbonat", "Polyurethan", "Polyethylenterephthalat", "Polymethylmethacrylat",
          "Polyethylenglykol", "Polypropylenglykol")),
    c("PE", "PP", "PS", "PVC", "PA", "PC", "PU", "PET", "PMMA", "Additive", "Additive"))
  expect_identical(canonical_polymer_vec(c("PolyEthylen", "Polyamid", "Polycarbonat")),
                   c("PE", "PA", "PC"))
  expect_false(fam("Polypropylenoxid") %in% "PP")
  # Polyamide not at the start of the name (was Mineral / Unknown)
  expect_identical(fam(c("Glass fibre reinforced polyamide", "Recycled polyamide", "PA-6",
                         "Polyphthalamide")), rep("PA", 4))
  expect_identical(fam(c("Polyamide (naturally occurring)", "Polyamide-imide")),
                   c("Protein", "Other polymer"))
  # A glass-filled compound is not glass; glass is
  expect_false(fam("Glass-filled PET") %in% "Mineral")
  expect_identical(fam(c("Glass", "Glass fibre")), c("Mineral", "Mineral"))
  # Chlorosulfonated polyethylene (CSM) is an elastomer, whichever word comes first
  expect_identical(fam(c("Chlorosulfonated polyethylene", "Polyethylene, chlorosulfonated",
                         "Hypalon")), rep("Rubber", 3))
  # Spellings of one polymer share its family (Exact would otherwise be impossible)
  expect_identical(fam(c("PAN", "Polyacrylonitrile", "Acrylic fibre")), rep("Acrylate", 3))
  expect_identical(score_tiered_agreement_vec("PAN", "Polyacrylonitrile"), "Exact")
  expect_identical(fam(c("PA-6", "Polyamide 6")), c("PA", "PA"))
  expect_identical(fam(c("PET-G", "Glycol-modified PET", "PETG")), rep("PET", 3))
  expect_identical(canonical_polymer_vec(c("PET-G", "Glycol-modified PET")), c("PETG", "PETG"))
  expect_identical(fam(c("Epoxide resin", "Epoxy resin")), c("Epoxy", "Epoxy"))
})

test_that("chlorinated PE is PE family in every spelling, one exact polymer CPE", {
  x <- c("Chlorinated polyethylene", "Polyethylene (chlorinated)", "Polyethylene, chlorinated", "CPE")
  expect_identical(fam(x), rep("PE", 4))
  expect_identical(canonical_polymer_vec(x), rep("CPE", 4))
  expect_identical(score_tiered_agreement_vec("Polyethylene (chlorinated)", "Chlorinated polyethylene"),
                   "Exact")
  expect_identical(score_tiered_agreement_vec("Polyethylene (chlorinated)", "PE"), "Family")
  expect_identical(fam("Chlorinated paraffin"), "Additive")
})

test_that("PBAT is its own polymer in Other polymer, not PET", {
  x <- c("PBAT", "Polybutylene adipate terephthalate", "Poly(butylene adipate-co-terephthalate)")
  expect_identical(fam(x), rep("Other polymer", 3))
  expect_identical(canonical_polymer_vec(x), rep("PBAT", 3))
  expect_identical(score_tiered_agreement_vec(c("PBAT", "PBAT"), c(x[2], "PET")),
                   c("Exact", "Disagree"))
  expect_identical(fam(c("Polybutylene terephthalate", "PBT")), c("PET", "PET"))
})

test_that("blends and lumped classes are Mixed and scored Unresolved", {
  x <- c("Polyethylene/polypropylene blend", "PE/PP", "PP + PE",
         "Acrylates/Polyurethane/Varnish", "Cotton/polyester")
  expect_identical(fam(x), rep("Mixed", 5))
  expect_identical(classify_category_vec("Mixed"), "Synthetic")
  # the name is kept as the exact polymer
  expect_identical(canonical_polymer_vec("Polyethylene/polypropylene blend"),
                   "POLYETHYLENE POLYPROPYLENE BLEND")
  expect_identical(score_tiered_agreement_vec(
    c("PE/PP", "Acrylates/Polyurethane/Varnish", "Acrylates/Polyurethane/Varnish", "PE/PP"),
    c("PP", "PMMA", "Talc", "PE/PP")),
    c("Unresolved", "Unresolved", "Unresolved", "Exact"))
  expect_false(family_agrees("Mixed", "Mixed"))
  # copolymers are one polymer; a plastic with a filler or pigment is the plastic
  expect_identical(
    fam(c("Polypropylene/polyethylene copolymer", "Vinyl chloride/vinyl acetate copolymer",
          "STYRENE/ACRYLONITRILE COPOLYMER", "Acrylonitrile/Butadiene/Styrene", "Nylon 6/6",
          "COLOR MASTERBATCH POLYETHYLENE + 30% RED PIGMENT #1", "Polyethylene/polyethylene glycol")),
    c("PP", "PVC", "ABS", "ABS", "PA", "PE", "Additive"))
})

test_that("audit: the vetoes see every '|' part of a name and of a library entry", {
  expect_identical(
    fam(c("TRADE X | POLYESTER | POLYURETHANE", "MAKROLON | POLYESTER | POLYCARBONATE",
          "POWDER COATING | POLYESTER | EPOXY POLYESTER", "X | POLYCARBONATE | POLYURETHANE",
          "PET | POLYESTER", "POLYESTER | CALCIUM CARBONATE")),
    c("PU", "PC", "Epoxy", "PU", "PET", "PET"))
  idx <- .prepare_library_index(data.frame(
    library = "L60035", entry = "ACMEFLEX 90A | POLYESTER | POLYURETHANE ELASTOMER"))
  expect_identical(fam("ACMEFLEX 90A", index = idx), "PU")
})

test_that("upper/lower case and bracket spelling do not change the family", {
  expect_identical(
    fam(c("polyethylene", "POLYETHYLENE", "PolyEthylene", "Poly(ethylene)",
          "POLY(ETHYLENE TEREPHTHALATE)", "poly(ethylene terephthalate)",
          "POLY(VINYL CHLORIDE)", "Poly(methyl methacrylate) 120000")),
    c("PE", "PE", "PE", "PE", "PET", "PET", "PVC", "PMMA"))
})

test_that("polymer-sounding non-plastics are not counted as plastics", {
  expect_identical(
    fam(c("POLYETHYLENE GLYCOL 4000", "PEG | MACROGOL 6000 | POLYETHYLENE GLYCOL 6000",
          "BRIJ (R) 78 | POLYETHYLENE GLYCOL OCTADECYL ETHER",
          "POLY(PROPYLENE GLYCOL) 500", "STEARAMIDE | OCTADECANAMIDE",
          "DIOCTYL PHTHALATE | BIS(2-ETHYLHEXYL) PHTHALATE", "IRGANOX 1010",
          "ANTIPYRINE | PHENAZONE | PHENYLONE")),
    c("Additive", "Additive", "Additive", "Additive", "Additive", "Additive",
      "Additive", "Unknown"))
  # polyesters / polyethers that merely start with "poly(ethylene|propylene ..."
  expect_identical(
    fam(c("POLYETHYLENEIMINE", "POLY(PROPYLENE ADIPATE)", "POLY(ETHYLENE SUCCINATE)")),
    rep("Other polymer", 3))
  # acrylic monomers are reagents, not acrylic plastic
  expect_identical(fam(c("BUTYL ACRYLATE", "ACRYLIC ACID")), c("Unknown", "Unknown"))
  # natural-product names that contain a pattern by accident
  expect_identical(fam(c("L-TYROSINE", "SPECTINOMYCIN DIHYDROCHLORIDE")),
                   c("Unknown", "Unknown"))
})

test_that("copolymers, blends and masterbatches go to the right family", {
  expect_identical(
    fam(c("Ethylene/Vinyl Acetate Copolymer 80:20",
          "COLOR MASTERBATCH POLY[ETHYLENE-CO-(VINYL ACETATE)] + 45% YELLOW PIGMENT #1",
          "ELVAX 265, COPOLYMER EVA TYPE",
          "COLOR MASTERBATCH POLYETHYLENE + 30% RED PIGMENT #1",
          "POLYPROPYLENE WITH 20% TALC",
          "STYRENE/ACRYLONITRILE COPOLYMER", "POLY(ACRYLONITRILE:BUTADIENE:STYRENE) #1",
          "POLY(STYRENE:BUTADIENE)", "POLY(STYRENE-ETHYLENE-BUTYLENE)",
          "KELTAN 512, COPOLYMER EPDM TYPE", "POLYSTYRENE HIGH IMPACT",
          "NYLON 6,T | POLYTRIMETHYL HEXAMETHYLENE TEREPHTHALAMIDE",
          "Poly(1,4-butylene Terephthalate)", "POLYACETAL",
          "EPOXY RESIN, BISPHENOL A + EPICHLOROHYDRIN", "POWDER COATING H50 | EPOXYPOLYESTER")),
    c("EVA", "EVA", "EVA", "PE", "PP", "ABS", "ABS", "Rubber", "Rubber", "Rubber",
      "PS", "PA", "PET", "POM", "Epoxy", "Epoxy"))
})

test_that("minerals, fillers and pigments get their own coarse families", {
  expect_identical(
    fam(c("Carbonate", "Sand", "CALCIUM CARBONATE", "TALC", "KAOLIN", "BARIUM SULFATE",
          "TITANIUM(IV) OXIDE ANATASE", "PIGMENT WHITE 6 BASED | TITANIUM DIOXIDE",
          "IRON OXIDE", "PIGMENT BLUE 15")),
    c(rep("Mineral", 6), rep("Pigment", 4)))
})

test_that("every family name classifies back to itself", {
  all_fams <- c(names(default_polymer_families), "Inorganic", "Other compound")
  expect_identical(fam(all_fams), all_fams)
  expect_identical(fam(toupper(all_fams)), all_fams)
})

test_that("categories cover every family and keep plastics apart", {
  cats <- classify_category_vec(c(names(default_polymer_families), "Inorganic",
                                  "Other compound", "Unknown"))
  expect_true(all(cats %in% material_category_levels))
  expect_false(any(cats[-length(cats)] == "Unknown"))
  expect_identical(classify_category_vec(c("EVA", "Other polymer", "Additive",
                                           "Pigment", "Mineral", "Inorganic",
                                           "Other compound")),
                   c("Synthetic", "Synthetic", "Additive/Pigment", "Additive/Pigment",
                     "Inorganic", "Inorganic", "Other"))
})

# --- Spectral-library index --------------------------------------------------

.toy_index <- function() {
  .prepare_library_index(data.frame(
    library  = c("L60002", "L60002", "L60019", "L60020", "L60020"),
    entry_id = 1:5,
    entry    = c("HOSTALEN GM 7040 | POLYETHYLENE",
                 "LUTENSOL XYZ | POLYETHYLENE GLYCOL ETHER",
                 "SODIUM CHLORIDE | HALITE",
                 "ACETAMINOPHEN | PARACETAMOL",
                 "KOHJIN VCI | CYANOMETHANE"),
    stringsAsFactors = FALSE))
}

test_that("trade names resolve through their library synonyms", {
  idx <- .toy_index()
  expect_identical(fam("Hostalen GM 7040"), "Unknown")          # no index
  expect_identical(fam(c("Hostalen GM 7040", "hostalen gm-7040", "HOSTALEN GM 7040 | POLYETHYLENE"),
                       index = idx), c("PE", "PE", "PE"))
  expect_identical(fam("Lutensol XYZ", index = idx), "Additive")
})

test_that("recognised non-plastic entries are labelled, unknown names stay Unknown", {
  idx <- .toy_index()
  expect_identical(fam(c("Halite", "Paracetamol", "something else"), index = idx),
                   c("Inorganic", "Other compound", "Unknown"))
  # A complete entry line is matched as a whole, not via a synonym it shares
  # with an unrelated entry.
  expect_identical(fam("KOHJIN VCI | CYANOMETHANE", index = idx), "Other compound")
})

test_that("the index can be switched off and is off for the test suite", {
  expect_null(spectral_library_dir())
  expect_null(get_spectral_library_index())
  withr_dir <- tempfile("no_such_dir")
  old <- options(ftir.spectral_library_dir = withr_dir)
  on.exit(options(old), add = TRUE)
  expect_null(spectral_library_dir())
})

test_that("a library listing PDF is parsed, wrapped entries re-joined", {
  skip_if_not_installed("pdftools")
  dir <- tempfile("spectral_libraries")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  pdf_path <- file.path(dir, "L69999 Test Raman Spectra Database.pdf")

  lines <- c(
    "S.T.Japan-Europe GmbH          Test Database          Raman Spectra",
    "L69999",
    "ACRYLIC ACID",
    paste0("BRIJ (R) 78 | POLYETHYLENE GLYCOL OCTADECYL ETHER | POLYOXYETHYLENE (20) ",
           "MONO-"),
    "1-OCTADECYL ETHER",   # wrapped tail: out of alphabetical order
    "HOSTALEN GM 7040 | POLYETHYLENE",
    "TALC",
    "contact@stjapan.de          www.stjapan.de          1 of 1",
    "All information within this document is the property of S.T.Japan-Europe GmbH"
  )
  grDevices::pdf(pdf_path, width = 11, height = 8.5, family = "Courier")
  graphics::par(mar = c(0, 0, 0, 0))
  graphics::plot.new()
  graphics::plot.window(xlim = c(0, 1), ylim = c(0, length(lines) + 1))
  graphics::text(0.01, rev(seq_along(lines)), lines, adj = 0, cex = 0.8)
  grDevices::dev.off()

  parsed <- parse_spectral_library_pdf(pdf_path)
  expect_identical(unique(parsed$library), "L69999")
  expect_identical(parsed$entry, c(
    "ACRYLIC ACID",
    paste0("BRIJ (R) 78 | POLYETHYLENE GLYCOL OCTADECYL ETHER | POLYOXYETHYLENE (20) ",
           "MONO-1-OCTADECYL ETHER"),
    "HOSTALEN GM 7040 | POLYETHYLENE",
    "TALC"))

  idx <- load_spectral_library_index(dir)
  expect_true(file.exists(file.path(dir, "library_index.csv")))
  expect_identical(fam(c("Hostalen GM 7040", "Brij (R) 78"), index = idx),
                   c("PE", "Additive"))
})

test_that("a reference chemical (Other compound) leaves a pair unresolved", {
  # The Raman libraries hold thousands of reference chemicals but almost no
  # natural fibres, so a natural particle often takes a chemical's spectrum.
  idx <- .toy_index()
  expect_identical(score_tiered_agreement_vec(c("Cellulose", "PE", "Paracetamol"),
                                              c("Paracetamol", "Cyanomethane", "Paracetamol"),
                                              index = idx),
                   c("Unresolved", "Unresolved", "Exact"))
  expect_false(family_agrees("Other compound", "Other compound"))
  # Inorganic stays a scored family
  expect_identical(score_tiered_agreement_vec("PE", "Halite", index = idx), "Disagree")
})
