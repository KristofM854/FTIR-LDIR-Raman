# =============================================================================
# 08b_material_map.R — Cross-instrument material equivalence mapping
# =============================================================================
#
# FTIR, Raman, and LDIR identify materials using different spectral libraries
# and nomenclature. This module provides:
#   1. Canonical (exact) polymer names: different spellings of one polymer
#      unified (canonical_polymer_vec)
#   2. A material family classification (PET → PET, Nylon 6 → PA, talc →
#      Mineral, PEG → Additive, ...)
#   3. A tiered agreement scorer: Exact / Family / Filler/pigment / Disagree
#   4. A category classifier: Synthetic / Semi-synthetic / Natural/Organic /
#      Additive/Pigment / Inorganic / Other / Unknown
#   5. An optional lookup in the local spectral-library index (the S.T. Japan
#      Raman library listings shipped with the WITec instrument), so trade
#      names and synonyms resolve to the same family as their generic name
#      ("HOSTALEN GM 7040" → its synonym "POLYETHYLENE" → PE).
#
# Instrument-specific vocabulary is translated before any of this, by the
# per-instrument material tables (inst/materials/<role>.csv, applied in
# read_instrument(), R/01_readers.R).
#
# Spectral-library index
# ----------------------
# The library listings are licensed and must not be committed: they live in the
# git-ignored `spectral_libraries/` folder at the repository root (one PDF per
# library, e.g. "L60035 Microplastics and Related Compounds.pdf"). On first use
# the PDFs are parsed (needs the `pdftools` package) into
# `spectral_libraries/library_index.csv`, which is reused until a PDF changes.
# Without the folder everything still works: classification then relies on the
# name rules alone, exactly as before the index existed.
# =============================================================================


# ---- Default material family definitions ----
# Each family maps a canonical family name to a character vector of patterns
# (case-insensitive, Perl regex). Patterns are tested against a flattened form
# of the name (upper case, brackets removed, "POLY(" joined to the monomer, so
# "Poly(ethylene terephthalate)" is seen as "POLYETHYLENE TEREPHTHALATE").
# Families are tried IN ORDER and the first match wins — so specific families
# sit above the generic ones they would otherwise fall into (PET above PE, the
# plastics above "Additive", everything above the "Other polymer" catch-all).

# Names that start like a commodity polymer but are something else: PEG and
# other polyether surfactants, polyethyleneimine, and the "POLY(ETHYLENE
# ADIPATE)"-type polyesters. Used as a negative lookahead after PE / PP.
.poly_not_polyolefin <- paste0(
  "(?!.*(GLYCOL|OXIDE\\b|IMINE|ETHER|ETHOXYL|TEREPH|NAPHTH|CHLOROSUL|",
  "ADIPATE|AZELATE|FUMARATE|MALEATE|PHTHALATE|SUCCINATE|SEBACATE|GLUTARATE|",
  "TETRAHYDRO|TERTAHYDRO|HEXACHLOR|ENDOMETHYLENE|DIMETHACRYLATE|CARBONATE|SULFIDE))"
)

# Names of polycarbonates, including the polyester carbonates (PEC). Shared by
# the PC family and the exclusion in the generic polyester rule of PET.
.pc_terms <- paste0(
  "POLY\\s*-?\\s*CARBONATE|POLY\\s*-?\\s*ESTER\\s*-?\\s*CARBONATE|",
  "BISPHENOL\\s*-?\\s*A\\s*CARBONATE"
)

# Polyurethanes, also when named after their polyol ("Polyester urethane",
# "Polyether urethane", "Polycarbonate polyurethane"): a urethane polymer is a
# PU whatever its soft segment, so these win over the polyester and PC rules.
# Ethyl urethane (ethyl carbamate, a small molecule) is not a PU.
.pu_terms <- "POLYURETHAN|\\bPOLY\\w*\\W+(\\w+\\W+)?URETHANE"

# Epoxy polyester (and the hybrids written the other way round, "polyester
# epoxy"), as one word, with a space or with a hyphen
.epoxy_polyester <- "EPOXY\\s*-?\\s*POLYESTER|POLYESTER\\s*-?\\s*EPOXY"

# The generic polyester rule of PET and the PC rule, and the names that veto
# them: a PC term, an epoxy polyester or a urethane (PET), a urethane (PC).
.pet_generic_polyester <- paste0("^(?!.*(", .pc_terms, "|", .epoxy_polyester, "|", .pu_terms,
                                 ")).*POLYESTER")
.pc_rule <- paste0("^(?!.*(", .pu_terms, ")).*(", .pc_terms, ")")

default_polymer_families <- list(
  # --- Synthetic polymers -----------------------------------------------------
  PET = c(
    "^PET$", "^PET\\s*-?\\s*G$", "^PBT$", "GLYCOL\\W*MODIFIED\\W*PET\\b",
    "\\b(POLY)?ETHYLENE\\s*TEREPH(?!.*AMIDE)",  # also catches the "terephtalate" typo
    # PBT and other terephthalate polyesters, but not the adipate
    # co-terephthalates (PBAT: its own polymer, family Other polymer)
    "^POLY(?!.*ADIPATE).*TEREPHT?HALATE",
    # Generic polyester, unless the name also has a PC term ("Poly(ester
    # carbonate)", "Polycarbonate polyester"): those go to PC below. A mineral
    # carbonate ("calcium carbonate filled") does not count as a PC term.
    # Epoxy polyesters, however spelled, go to Epoxy below, polyester
    # urethanes to PU. Also vetoed by another "|" part of the name
    # (.family_context_veto).
    .pet_generic_polyester
  ),
  PP = c(
    "^PP$", "^BOPP$", "^CPP$", "^POLYPRO$",
    paste0("POLYPROPYLENE?+(?!\\s*-?\\s*(GLYCOL|OXIDE\\b|ADIPATE|FUMARATE|MALEATE|",
           "ISOPHTHALATE|PHTHALATE|SUCCINATE|SEBACATE|HEXACHLOR|TETRAHYDRO|",
           "TERTAHYDRO|CARBONATE))")
  ),
  EVA = c(
    "^EVA$",
    "ETHYLENE\\W*(CO\\W*)?VINYL\\s*ACETATE",
    "\\bEVA\\b(?!L)",                      # "COPOLYMER EVA TYPE", not EVAL (EVOH)
    "\\(EVA\\)"
  ),
  PE = c(
    "^PE$", "^(HD|LD|LLD|MD|VLD|UHMW)PE$", "^PE[- ]?(HD|LD|LLD|MD|UHMW)$",
    "^CPE$",                               # chlorinated PE (every spelling is PE family)
    paste0("^(?!.*CHLOROSULF).*POLYETHYLENE(?!\\s*-\\s*CO\\b|\\s*:)", .poly_not_polyolefin),
    "(HIGH|LOW|MEDIUM)[ .-]?DENSITY[ -]?POLYETHYLENE"
  ),
  ABS = c(
    "^ABS$", "^SAN$", "^ASA$", "^AES$",
    "ACRYLONITRILE.*BUTADIENE.*STYRENE",
    "STYRENE\\W*(CO\\W*)?ACRYLONITRILE",
    "ACRYLONITRILE\\W*(CO\\W*)?STYRENE",
    "ACRYLONITRILE\\W*(CO\\W*)?ETHYLENE\\W*(CO\\W*)?PROPYLENE\\W*(CO\\W*)?STYRENE",
    "COPOLYMER (ABS|SAN) TYPE"
  ),
  PS = c(
    "^PS$", "^EPS$", "^XPS$", "^HIPS$",
    "POLYSTYRENE(?!.*(SULFON|\\bCO\\b|:|BLOCK|-B-|BUTADIENE|ISOPRENE|BUTYLENE))",
    "^STYRENE POLYMER$", "STYROFOAM"
  ),
  PVC = c(
    "^U?PVC$", "^VINYON$",
    "POLYVINYL\\s*CHLORIDE",
    "VINYL\\s*CHLORIDE\\s*/\\s*VINYL\\s*ACETATE",
    "VINYL\\s*ACETATE\\s*:\\s*VINYL\\s*CHLORIDE"
  ),
  PA = c(
    "^PA$", "^PA\\s?-?\\s?\\d", "\\bNYLON",
    # anywhere in the name ("Glass fibre reinforced polyamide"), but NOT the
    # LDIR "Polyamide (naturally occurring)" (Protein) or polyamide-imide
    "^(?!.*(NATURAL|OCCURRING|IMIDE)).*\\bPOLYAMIDE",
    "POLYPHTHALAMIDE",
    "POLY\\s*CAPROLACTAM", "POLYLAURYLLACTAM", "POLYUNDECANOAMIDE",
    "POLYHEXAMETHYLENE\\s*(ADIPAMIDE|SEBACAMIDE|DODECANEDIAMIDE|NONANEDIAMIDE|AZELAMIDE)",
    "TEREPHTHALAMIDE", "PHENYLENE\\s*ISOPHT?HALAMIDE", "\\bARAMIDS?\\b"
  ),
  PC = c(
    "^PC$",
    # incl. polyester carbonates (PEC); polycarbonate urethanes are PU
    .pc_rule
  ),
  PMMA = c(
    "^PMMA$", "^ACRYLIC$", "PLEXIGLAS", "PERSPEX",
    "POLY\\s*METHYL\\s*METHACRYLATE(?!.*(:|\\bCO\\b|BUTYL|STYRENE))",
    "^METHYL METHACRYLATE POLYMER$"
  ),
  PU = c(
    "^PUR?$",
    .pu_terms,
    "POLYISOCYANATE", "DIISOCYANATE BASED", "POLYPHENYL ISOCYANATE"
  ),
  PTFE = c(
    "^PTFE$",
    "POLYTETRAFLUOROETHYLENE(?!\\s*-\\s*CO\\b)",
    "TEFLON"
  ),
  POM = c(
    "^POM$", "POLYACETAL", "POLYOXYMETHYLENE", "ACETAL\\s*(BASED\\s*)?(CO)?POLYMER",
    "DELRIN"
  ),
  Epoxy = c(
    "^EPOXY", "EPOXY\\s*RESIN", "EPOXIDE\\s*RESIN", .epoxy_polyester, "ARALDITE",
    "BISPHENOL\\s*-?\\s*A\\W*(CO\\W*)?EPICHLOR"
  ),
  Rubber = c(
    "RUBBER", "^SBR$", "^NBR$", "^EPDM$", "^EPM$", "^SBS$", "^SEBS$", "^IIR$",
    "\\bTIRES?\\b", "\\bTYRES?\\b",
    "COPOLYMER (EPDM|SBR) TYPE", "POLYMER PB TYPE",
    "POLYBUTADIENE", "POLYISOPRENE", "POLYCHLOROPRENE", "NEOPRENE", "POLYISOBUTYLENE",
    "ISOBUTYLENE\\W*(CO\\W*)?ISOPRENE",
    "STYRENE\\W*(CO\\W*)?(BUTADIENE|ISOPRENE|ETHYLENE\\W*BUTYLENE)",
    "BUTADIENE\\W*(CO\\W*)?(STYRENE|ACRYLONITRILE)",
    "ACRYLONITRILE\\W*(CO\\W*)?BUTADIENE",
    "ETHYLENE\\W*(CO\\W*)?PROPYLENE(?!.*GLYCOL)",
    "\\bLATEX\\b", "ELASTOMER",
    "CHLOROSULF\\w*\\W*POLYETHYLENE", "POLYETHYLENE\\W*CHLOROSULF", "HYPALON", "^CSM$"
  ),
  # --- Semi-synthetic -----------------------------------------------------------
  # Regenerated or derivatised cellulose: man-made fibres and films. Listed
  # before "Cellulose" so that "Cellulose acetate" lands here.
  "Regenerated cellulose" = c(
    "CELLULOS\\w*\\s*(DI|TRI)?\\s*(ACETATE|NITRATE|PROPIONATE|BUTYRATE|XANTHATE)",
    "(ACETATE|NITRATE|PROPIONATE|BUTYRATE).*CELLULOS", "NITRO\\s*CELLULOSE",
    "(METHYL|ETHYL|PROPYL|CARBOXY\\w*)\\s*CELLULOSE", "REGENERATED\\s*CELLULOS",
    "^CAB$", "CARMELLOSE", "CELLOPHANE",
    "Rayon", "Viscose", "Lyocell", "\\bMODAL\\b"
  ),
  # --- Natural / organic ------------------------------------------------------------
  # Native cellulose (paper, cotton, plant fibre; LDIR "Cellulosic"): its own
  # family, so cellulose hits of two instruments agree, but not a plastic.
  Cellulose = c(
    "Cellulos", "Cotton"
  ),
  Acrylate = c(
    # Acrylic polymers only — the monomers (butyl acrylate, acrylic acid, ...)
    # are reagents, not particles of plastic.
    "^ACRYL(ATE|AMIDE)S?$", "^POLY.*ACRYL", "ACRYL.*(CO|TER)POLYMER",
    "(CO|TER)POLYMER.*ACRYL", "ACRYLATE BASED", "IONOMER",
    "EUDRAGIT", "CARBOPOL", "ACRITAMER",
    "^PAN$", "ACRYLIC\\s*FIB(RE|ER)S?", "MODACRYLIC"     # polyacrylonitrile (fibres)
  ),
  # --- Natural / organic ------------------------------------------------------------
  Protein = c(
    # LDIR "Polyamide (naturally occurring)": natural polyamide is protein
    # (wool, silk, skin); listed here so it agrees with those, not with nylon
    "POLYAMIDE.*NATURAL", "NATURAL.*POLYAMIDE",
    "Protein", "Keratin", "Silk", "^Wool$",
    "COLLAGEN", "\\bGELATINE?\\b", "CASEIN", "ALBUMIN", "FIBROIN"
  ),
  Chitin = c(
    "Chitin", "Chitosan"
  ),
  Natural = c(
    "naturally\\s*occurring",
    "^Natural$", "^Organic$", "^Biofilm$",
    "^(?!GLUE).*\\bWOOD\\b", "LIGNIN", "STARCH", "POLYSACCHARID", "\\bPECTINE?\\b", "POLYGALACTURON",
    "CARRAGEENAN", "\\bAGAR\\b", "ALGINATE", "CAROTEN", "CHLOROPHYLL",
    "BEESWAX", "CARNAUBA", "SHELLAC", "COLOPHONY", "\\bROSIN\\b", "\\bAMBER\\b",
    "\\bCOPAL\\b", "\\bDAMMAR\\b", "BALSAM", "PINE RESIN", "GUAJAC", "\\bGUM\\b"
  ),
  # --- Additives and colourants (found in/on plastics, not a polymer) -------------
  Additive = c(
    # polyether surfactants / PEG — the main false "PE" hit in the libraries
    "POLYETHYLENE\\s*-?\\s*GLYCOL", "^PEG\\b", "MACROGOL", "POLYOXYETHYLENE",
    "POLYSORBATE", "\\bTWEEN\\b", "\\bTRITON\\b", "\\bBRIJ\\b", "\\bIGEPAL\\b",
    "POLOXAMER", "POLYPROPYLENE\\s*-?\\s*GLYCOL", "POLYETHYLENE\\s*OXIDE\\b",
    # plasticisers
    "^(?!POLY).*PHTHALATE", "^(?!POLY).*\\b(DI|BIS).*ADIPATE", "TRIMELLITATE",
    "(TRIBUTYL|TRIETHYL|ACETYL TRIBUTYL) CITRATE", "(TRICRESYL|TRIPHENYL) PHOSPHATE",
    "CHLORINATED PARAFFIN", "PLASTICI[SZ]ER",
    # antioxidants, UV and heat stabilisers
    "IRGANOX", "IRGAFOS", "TINUVIN", "CHIMASSORB", "^BHT$",
    "BUTYLATED HYDROXYTOLUENE", "ANTIOXIDANT", "UV ABSORBER",
    # slip agents, lubricants, flame retardants
    "ERUCAMIDE", "OLEAMIDE", "STEARAMIDE", "^(?!POLY).*STEARATE",
    "DECABROMO", "TETRABROMOBISPHENOL", "HEXABROMOCYCLODODECANE", "FLAME RETARDANT"
  ),
  Pigment = c(
    "PIGMENT", "\\bDYES?\\b",
    "^(ACID|BASIC|DIRECT|DISPERSE|REACTIVE|SOLVENT|VAT|MORDANT|FOOD) (RED|BLUE|YELLOW|GREEN|BLACK|BROWN|VIOLET|ORANGE|WHITE)\\b",
    "PHTHALOCYANIN", "QUINACRIDON", "ULTRAMARINE", "PRUSSIAN BLUE", "INDIGO",
    "ALIZARIN", "RHODAMINE",
    "TITANIUM\\s*DIOXIDE", "TITANIUM\\s*\\(?IV\\)?\\s*OXIDE", "^TIO2$", "ANATASE", "RUTILE",
    "CARBON BLACK", "LAMP\\s*BLACK", "IVORY BLACK",
    "IRON\\s*\\(?III\\)?\\s*OXIDE", "IRON OXIDE", "FERRIC OXIDE", "HA?EMATITE",
    "MAGNETITE", "GOETHITE", "OCHRE",
    "ZINC OXIDE", "ZINC WHITE", "LITHOPONE",
    "CHROME (YELLOW|GREEN|OXIDE)", "CADMIUM (RED|YELLOW|SULFIDE|SELENIDE)"
  ),
  # --- Minerals and fillers ---------------------------------------------------------
  Mineral = c(
    "^Carbonate$", "^Sand$",
    "CALCIUM CARBONATE", "MAGNESIUM CARBONATE", "BASIC.*CARBONATE", "CARBONATE,? BASIC",
    "CALCITE", "ARAGONITE", "DOLOMITE", "MAGNESITE", "\\bCHALK\\b", "LIMESTONE",
    "QUARTZ", "\\bSILICA\\b", "SILICON\\s*(\\(?IV\\)?\\s*)?(DI)?OXIDE", "CRISTOBALITE",
    "^GLASS(?!.*\\b(FILLED|REINFORCED|GF)\\b)", "KAOLIN", "\\bTALC\\b", "\\bMICA\\b", "MUSCOVITE", "BIOTITE",
    "(?<!HYPO)\\bCHLORITE\\b", "FELDSPAR", "ALBITE", "ORTHOCLASE", "MONTMORILLONITE",
    "BENTONITE", "ILLITE", "\\bCLAY\\b", "ZEOLITE", "(?<!ORTHO)SILICATE",
    "GYPSUM", "CALCIUM SULFATE", "BARIUM SULFATE", "BARYTE", "BARITE", "ANHYDRITE",
    "APATITE", "CALCIUM PHOSPHATE", "DIATOM"
  ),
  # --- Any other synthetic polymer (catch-all, keep LAST) ---------------------------
  "Other polymer" = c(
    paste0("^POLY(?!(SORBATE|OXYETHYLENE|GLYC|SACCHAR|GALACTURON|MYXIN|PHOSPH|",
           "SULFIDE|CHLORO(TER|BI)PHENYL|AMINE|ALKYLBENZENE|POX))"),
    "COPOLYMER", "TERPOLYMER", "\\bRESIN\\b",
    "^(PVDF|PVDC|PVA|PVAC|PVB|PVOH|EVOH|PEEK|PPS|PSU|PES|PEI|PLA|PCL|PBS|PHB|PHA|PBAT|PVP|PPO|PPE|PEO|PDMS|PI)$",
    "SILICONE", "SILOXANE", "DIMETHICONE"
  )
)


# ---- Category classification ----

synthetic_families    <- c("PET", "PP", "PE", "PS", "PVC", "PA", "PC",
                           "PMMA", "PU", "PTFE", "ABS", "Rubber",
                           "EVA", "POM", "Epoxy", "Acrylate", "Other polymer",
                           "Mixed")
# Regenerated cellulose (rayon, viscose, cellulose acetate) only; native
# cellulose is natural. Acrylic polymers, polyacrylonitrile included, are
# synthetic.
semi_synthetic_families <- c("Regenerated cellulose")
natural_families      <- c("Cellulose", "Protein", "Chitin", "Natural")
additive_families     <- c("Additive", "Pigment")
inorganic_families    <- c("Mineral", "Inorganic")
other_compound_families <- c("Other compound")

# Reporting order of the categories (tables, summaries).
material_category_levels <- c("Synthetic", "Semi-synthetic", "Natural/Organic",
                              "Additive/Pigment", "Inorganic", "Other", "Unknown")

# Families assigned only from the spectral-library index (no name rule can
# produce them): a recognised entry of the inorganics library that no rule
# above claims is "Inorganic"; any other recognised entry is "Other compound"
# (a known reference substance — a drug, solvent, reagent — rather than an
# unidentified name, which stays "Unknown").
.inorganic_library_ids <- c("L60019")


# ---- Blends and lumped classes ("Mixed") ----
# A name joining materials of two or more families ("Polyethylene/polypropylene
# blend", "PE/PP", LDIR's class "Acrylates/Polyurethane/Varnish") does not
# identify one family: picking the first family the rules reach would assert
# a polymer the instrument did not. Such a name gets the family "Mixed"
# (category Synthetic, as one component at least is a plastic); a pair with it
# is Unresolved, and Exact only against the same name. Copolymers are one
# polymer ("Vinyl chloride/vinyl acetate copolymer"), and a plastic with a
# filler, pigment or additive is the plastic ("Polyethylene + 30% pigment").
mixed_family <- "Mixed"
.blend_separator <- "\\s*(/|\\+|&|\\bAND\\b)\\s*"
.copolymer_word  <- "COPOLYMER|TERPOLYMER|\\bCO\\b"
.blend_component_families <- function() c(setdiff(synthetic_families, mixed_family),
                                         semi_synthetic_families, natural_families)

#' Is a flattened name a blend of two or more material families (one a plastic)?
.is_blend <- function(flat, fam_regex) {
  if (!grepl(.blend_separator, flat, perl = TRUE) ||
      grepl(.copolymer_word, flat, perl = TRUE)) return(FALSE)
  seg <- trimws(strsplit(flat, .blend_separator, perl = TRUE)[[1]])
  seg <- sub("\\s*\\bBLENDS?\\b\\s*", " ", seg[nzchar(seg)], perl = TRUE)
  if (length(seg) < 2) return(FALSE)
  fams <- unique(vapply(trimws(seg), .first_family, character(1), fam_regex = fam_regex,
                        USE.NAMES = FALSE))
  fams <- fams[fams %in% .blend_component_families()]
  length(fams) >= 2 && any(fams %in% c(synthetic_families, semi_synthetic_families))
}

# ---- Name normalisation ----

#' Normalise a material name for matching: upper case, typographic dashes
#' replaced by "-", runs of whitespace collapsed.
#'
#' @param x Character vector
#' @return Character vector
.ascii_dashes <- function(x) gsub("[\u2010-\u2015\u2212]", "-", x, perl = TRUE)

normalize_material_key <- function(x) {
  x <- enc2utf8(as.character(x))
  x[is.na(x)] <- ""
  # U+2010..U+2015 and U+2212: hyphen, non-breaking hyphen, figure dash, en/em
  # dash, horizontal bar, minus — the PDFs and some exports use them for "-".
  x <- .ascii_dashes(x)
  x <- toupper(x)
  trimws(gsub("\\s+", " ", x))
}

# German polymer names (PerkinElmer libraries export e.g. "PolyEthylen"), as
# whole words, and their English form. Without this they missed the English
# rules: "Polyamid" fell into "Other polymer" (a Disagree against "Polyamide"),
# "Polypropylenglykol" into PP.
.german_polymer_words <- c(
  POLYETHYLEN = "POLYETHYLENE", POLYPROPYLEN = "POLYPROPYLENE", POLYSTYROL = "POLYSTYRENE",
  POLYAMID = "POLYAMIDE", POLYCARBONAT = "POLYCARBONATE", POLYURETHAN = "POLYURETHANE",
  POLYVINYLCHLORID = "POLYVINYL CHLORIDE",
  POLYETHYLENTEREPHTHALAT = "POLYETHYLENE TEREPHTHALATE",
  POLYBUTYLENTEREPHTHALAT = "POLYBUTYLENE TEREPHTHALATE",
  POLYMETHYLMETHACRYLAT = "POLYMETHYL METHACRYLATE",
  POLYETHYLENGLYKOL = "POLYETHYLENE GLYCOL", POLYPROPYLENGLYKOL = "POLYPROPYLENE GLYCOL",
  POLYETHYLENOXID = "POLYETHYLENE OXIDE", POLYPROPYLENOXID = "POLYPROPYLENE OXIDE",
  POLYTETRAFLUORETHYLEN = "POLYTETRAFLUOROETHYLENE", POLYOXYMETHYLEN = "POLYOXYMETHYLENE",
  POLYACRYLNITRIL = "POLYACRYLONITRILE",
  TEREPHTHALAT = "TEREPHTHALATE", GLYKOL = "GLYCOL", OXID = "OXIDE", CHLORID = "CHLORIDE"
)

# Form the family patterns are tested against: brackets dropped, "POLY ("
# joined to its monomer, so "Poly(vinyl chloride)" reads "POLYVINYL CHLORIDE",
# and German polymer words in English.
.flatten_for_rules <- function(x) {
  x <- normalize_material_key(x)
  x <- gsub("[][(){}]", " ", x)
  x <- trimws(gsub("\\s+", " ", x))
  x <- gsub("\\bPOLY\\s+(?=[A-Z])", "POLY", x, perl = TRUE)
  for (w in names(.german_polymer_words))
    x <- gsub(paste0("(?<![A-Z0-9])", w, "(?![A-Z0-9])"), .german_polymer_words[[w]], x,
              perl = TRUE)
  x
}

# Lookup key for the library index: only letters and digits survive, so case,
# spacing, brackets and punctuation differences never prevent a match.
.library_lookup_key <- function(x) gsub("[^A-Z0-9]", "", normalize_material_key(x))


# ---- Spectral-library index ----

.material_index_env <- new.env(parent = emptyenv())

#' Locate the spectral-library folder.
#'
#' Uses option `ftir.spectral_library_dir` when set (set it to NA to disable the
#' index, as the test suite does); otherwise looks for `spectral_libraries/` in
#' the working directory and up to two levels above it (main.R runs from the
#' repo root, the Shiny app from shiny_app/, tests from tests/testthat/).
#'
#' @return Directory path, or NULL when none is found / the index is disabled.
spectral_library_dir <- function() {
  opt <- getOption("ftir.spectral_library_dir")
  if (!is.null(opt)) {
    if (length(opt) != 1 || is.na(opt) || !nzchar(opt) || !dir.exists(opt)) return(NULL)
    return(normalizePath(opt, winslash = "/"))
  }
  cands <- c("spectral_libraries", file.path("..", "spectral_libraries"),
             file.path("..", "..", "spectral_libraries"))
  hit <- cands[dir.exists(cands)]
  if (length(hit) == 0) return(NULL)
  normalizePath(hit[[1]], winslash = "/")
}

#' Parse one S.T. Japan library listing (PDF) into entries.
#'
#' Each line of the listing is one library entry; synonyms of the same entry are
#' separated by " | ". Page headers/footers and the closing
#' legal notice are dropped. Entries too long for
#' the page are wrapped onto the next line; a line is re-joined to the one above
#' when that one reaches the right margin and the line breaks the listing's
#' alphabetical order.
#'
#' @param pdf_path Path to the PDF
#' @return data.frame(library, entry) — one row per entry, synonyms unsplit
parse_spectral_library_pdf <- function(pdf_path) {
  if (!requireNamespace("pdftools", quietly = TRUE))
    stop("Reading the spectral-library PDFs needs the 'pdftools' package: ",
         "install.packages('pdftools')")
  lib_id <- regmatches(basename(pdf_path), regexpr("L\\d{5}", basename(pdf_path)))
  if (length(lib_id) == 0) lib_id <- tools::file_path_sans_ext(basename(pdf_path))

  pages <- pdftools::pdf_text(pdf_path)
  lines <- unlist(strsplit(pages, "\n", fixed = TRUE), use.names = FALSE)
  lines <- trimws(.ascii_dashes(enc2utf8(lines)))
  junk <- !nzchar(lines) |
    grepl("S\\.T\\.Japan|stjapan\\.de|^L\\d{5}$|\\d+ of \\d+$", lines)
  lines <- lines[!junk]
  # The listing ends with the vendor's copyright notice and disclaimer.
  legal <- grep("^All information within this document|copyright", lines,
                ignore.case = TRUE)
  if (length(legal) > 0) lines <- lines[seq_len(legal[1] - 1L)]
  if (length(lines) == 0) return(data.frame(library = character(0), entry = character(0)))

  wrap_at <- 0.8 * max(nchar(lines))
  # Locale-independent "a sorts before b", on letters and digits only (the
  # listing's own ordering of brackets and punctuation is not byte order).
  key <- function(x) utf8ToInt(gsub("[^A-Z0-9]", "", toupper(x)))
  before <- function(a, b) {
    ia <- key(a); ib <- key(b)
    n <- min(length(ia), length(ib))
    d <- which(ia[seq_len(n)] != ib[seq_len(n)])[1]
    if (is.na(d)) length(ia) < length(ib) else ia[d] < ib[d]
  }
  out <- character(0)
  for (i in seq_along(lines)) {
    ln <- lines[i]
    k <- length(out)
    # A wrapped tail follows a line that reached the right margin and does not
    # fit the alphabetical order between the entry above and the line below.
    # (Some listings clip long names instead of wrapping; there the next line
    # is a regular entry and stays in order.)
    if (k > 0 && nchar(lines[i - 1L]) >= wrap_at &&
        (before(ln, out[k]) || (i < length(lines) && before(lines[i + 1L], ln)))) {
      sep <- if (grepl("-$", lines[i - 1L])) "" else " "
      out[k] <- paste0(out[k], sep, ln)
    } else {
      out <- c(out, ln)
    }
  }
  data.frame(library = lib_id, entry = out, stringsAsFactors = FALSE)
}

#' Build (or refresh) the spectral-library index CSV from the PDFs in `dir`.
#'
#' @param dir Folder holding the library PDFs
#' @param out_csv Where to write the index
#' @return The index data.frame(library, entry_id, entry), invisibly
build_spectral_library_index <- function(dir = spectral_library_dir(),
                                         out_csv = file.path(dir, "library_index.csv")) {
  if (is.null(dir) || !dir.exists(dir)) stop("Spectral-library folder not found")
  pdfs <- list.files(dir, pattern = "\\.pdf$", full.names = TRUE, ignore.case = TRUE)
  if (length(pdfs) == 0) stop("No library PDFs in ", dir)
  idx <- do.call(rbind, lapply(sort(pdfs), parse_spectral_library_pdf))
  idx$entry_id <- seq_len(nrow(idx))
  idx <- idx[, c("library", "entry_id", "entry")]
  utils::write.csv(idx, out_csv, row.names = FALSE, fileEncoding = "UTF-8")
  invisible(idx)
}

# Turn the entry table into the in-memory lookup: key → entry ids, and each
# entry's synonyms.
.prepare_library_index <- function(idx) {
  syn <- strsplit(idx$entry, "\\s*\\|\\s*")
  syn <- lapply(syn, function(s) unique(trimws(s[nzchar(trimws(s))])))
  rows <- rep(seq_len(nrow(idx)), lengths(syn))
  keys <- .library_lookup_key(unlist(syn, use.names = FALSE))
  # The full line is also a key, for exports that print the whole entry.
  keys <- c(keys, .library_lookup_key(idx$entry))
  rows <- c(rows, seq_len(nrow(idx)))
  ok <- nzchar(keys)
  list(
    library  = idx$library,
    synonyms = syn,
    by_key   = split(rows[ok], keys[ok])
  )
}

#' Load the spectral-library index, building or refreshing the CSV as needed.
#'
#' @param dir Folder holding the PDFs (and the cached library_index.csv)
#' @return Prepared index (list), or NULL when unavailable
load_spectral_library_index <- function(dir = spectral_library_dir()) {
  if (is.null(dir)) return(NULL)
  csv  <- file.path(dir, "library_index.csv")
  pdfs <- list.files(dir, pattern = "\\.pdf$", full.names = TRUE, ignore.case = TRUE)
  stale <- length(pdfs) > 0 &&
    (!file.exists(csv) || any(file.mtime(pdfs) > file.mtime(csv)))
  idx <- NULL
  if (stale && requireNamespace("pdftools", quietly = TRUE)) {
    idx <- tryCatch(build_spectral_library_index(dir, csv), error = function(e) {
      message("Spectral-library index: could not parse the PDFs (",
              conditionMessage(e), ")")
      NULL
    })
  } else if (stale && !file.exists(csv)) {
    message("Spectral-library index: PDFs found in ", dir, " but the 'pdftools' ",
            "package is not installed, so they are ignored. ",
            "install.packages('pdftools') to use them.")
  }
  if (is.null(idx) && file.exists(csv)) {
    idx <- utils::read.csv(csv, stringsAsFactors = FALSE, encoding = "UTF-8")
  }
  if (is.null(idx) || nrow(idx) == 0) return(NULL)
  message("Spectral-library index: ", nrow(idx), " entries from ",
          length(unique(idx$library)), " libraries (", dir, ")")
  .prepare_library_index(idx)
}

#' The spectral-library index in use (loaded once per session, on first use).
#'
#' @return Prepared index, or NULL when no library folder is available
get_spectral_library_index <- function() {
  dir <- spectral_library_dir()
  dir_key <- if (is.null(dir)) "" else dir
  if (!identical(.material_index_env$dir, dir_key)) {
    .material_index_env$index <- load_spectral_library_index(dir)
    .material_index_env$dir   <- dir_key
  }
  .material_index_env$index
}

#' What the material classification used in this session, for the manifest.
#'
#' Family assignments differ with and without the licensed library index, so
#' a run records whether it was used and which version (md5 of the cached
#' library_index.csv; the folder path itself is not recorded).
#'
#' @return list(used, n_entries, n_libraries, libraries, index_md5)
spectral_library_index_status <- function() {
  idx <- get_spectral_library_index()
  if (is.null(idx)) return(list(used = FALSE))
  dir <- spectral_library_dir()
  csv <- if (is.null(dir)) NA_character_ else file.path(dir, "library_index.csv")
  list(used        = TRUE,
       n_entries   = length(idx$library),
       n_libraries = length(unique(idx$library)),
       libraries   = sort(unique(idx$library)),
       index_md5   = if (!is.na(csv) && file.exists(csv))
                       unname(tools::md5sum(csv)) else NA_character_)
}


#' Find a material name in the spectral-library index.
#'
#' @param name Character scalar
#' @param index Prepared index (see get_spectral_library_index())
#' @return List(synonyms, libraries) of every matching entry, or NULL
lookup_library_entry <- function(name, index = get_spectral_library_index()) {
  if (is.null(index)) return(NULL)
  # The whole name first: an export that prints the complete entry line must
  # not be mixed up with another entry that merely shares one synonym.
  key  <- .library_lookup_key(name)
  rows <- if (nzchar(key)) index$by_key[[key]]
  if (is.null(rows)) {
    parts <- strsplit(name, "\\s*\\|\\s*")[[1]]
    rows <- unique(unlist(index$by_key[intersect(.library_lookup_key(parts),
                                                  names(index$by_key))],
                          use.names = FALSE))
  }
  if (length(rows) == 0) return(NULL)
  list(synonyms  = unique(unlist(index$synonyms[rows], use.names = FALSE)),
       libraries = unique(index$library[rows]))
}


# ---- Family classification ----

# Rules whose exclusions must see the whole name, not one "|" part of it: a
# library entry or export lists synonyms as "A | B | C", and the parts are
# classified together ("TRADE X | POLYESTER | POLYURETHANE" is a PU, not a
# polyester). When any part matches `veto`, the family's `pattern` is dropped.
.family_context_veto <- list(
  PET = list(pattern = .pet_generic_polyester,
             veto = paste(.pc_terms, .epoxy_polyester, .pu_terms, sep = "|")),
  PC  = list(pattern = .pc_rule, veto = .pu_terms)
)

# One combined regex per family (patterns OR-ed), compiled lazily per family
# list; attribute "veto": per family, the veto and the regex without the
# vetoed pattern (NA when nothing is left).
.family_regex <- function(families) {
  rx <- function(p) if (length(p)) paste0("(?:", p, ")", collapse = "|") else NA_character_
  out <- vapply(families, rx, character(1))
  veto <- list()
  for (f in intersect(names(.family_context_veto), names(families))) {
    v <- .family_context_veto[[f]]
    keep <- setdiff(families[[f]], v$pattern)
    if (length(keep) < length(families[[f]])) veto[[f]] <- list(veto = v$veto, regex = rx(keep))
  }
  attr(out, "veto") <- veto
  out
}

.first_family <- function(strings, fam_regex) {
  if (length(strings) == 0) return(NA_character_)
  vetoes <- attr(fam_regex, "veto")
  for (fam in names(fam_regex)) {
    rx <- fam_regex[[fam]]
    v <- vetoes[[fam]]
    if (!is.null(v) && any(grepl(v$veto, strings, ignore.case = TRUE, perl = TRUE))) rx <- v$regex
    if (!is.na(rx) && any(grepl(rx, strings, ignore.case = TRUE, perl = TRUE)))
      return(fam)
  }
  NA_character_
}

#' Classify a raw material name into a material family
#'
#' 1. A name that already is a family name ("PE", "Other polymer") is kept.
#' 2. The family rules are tried on the name (each "|"-separated part).
#' 3. If none matches and the spectral-library index is available, the rules are
#'    tried on every synonym of the matching library entry — that is how trade
#'    names ("LUPOLEN 6021 D") resolve to their polymer.
#' 4. A recognised library entry that no rule claims becomes "Inorganic" (from
#'    the inorganics library) or "Other compound".
#'
#' @param name Character scalar — raw material name
#' @param families Named list of character vectors (family → regex patterns)
#' @param index Spectral-library index (NULL = name rules only)
#' @return Character scalar — family name, or "Unknown"
classify_family <- function(name, families = default_polymer_families,
                            index = get_spectral_library_index()) {
  if (is.na(name) || !nzchar(trimws(name))) return("Unknown")
  fam_regex <- .family_regex(families)
  .classify_one(name, families, fam_regex, index)
}

.classify_one <- function(name, families, fam_regex, index) {
  key <- normalize_material_key(name)
  all_fams <- c(names(families), "Inorganic", "Other compound", mixed_family)
  same <- all_fams[toupper(all_fams) == key]
  if (length(same) > 0) return(same[[1]])

  parts <- trimws(strsplit(name, "|", fixed = TRUE)[[1]])
  flat <- .flatten_for_rules(parts[nzchar(parts)])
  if (any(vapply(flat, .is_blend, logical(1), fam_regex = fam_regex))) return(mixed_family)
  fam <- .first_family(flat, fam_regex)
  if (!is.na(fam)) return(fam)

  hit <- lookup_library_entry(name, index)
  if (is.null(hit)) return("Unknown")
  fam <- .first_family(.flatten_for_rules(hit$synonyms), fam_regex)
  if (!is.na(fam)) return(fam)
  if (any(hit$libraries %in% .inorganic_library_ids)) "Inorganic" else "Other compound"
}


#' Vectorized family classification
#'
#' Each distinct name is classified once.
#'
#' @param names Character vector of raw material names
#' @param families Named list of character vectors
#' @param index Spectral-library index (NULL = name rules only)
#' @return Character vector of family names
classify_family_vec <- function(names, families = default_polymer_families,
                                index = get_spectral_library_index()) {
  names <- as.character(names)
  if (length(names) == 0) return(character(0))
  fam_regex <- .family_regex(families)
  u <- unique(names)
  fam_u <- vapply(u, function(n) {
    if (is.na(n) || !nzchar(trimws(n))) "Unknown"
    else .classify_one(n, families, fam_regex, index)
  }, character(1), USE.NAMES = FALSE)
  fam_u[match(names, u)]
}


#' Classify a material family into a reporting category
#'
#' @param family Character scalar — material family name
#' @return One of `material_category_levels`
classify_category <- function(family) {
  if (family %in% synthetic_families)      return("Synthetic")
  if (family %in% semi_synthetic_families) return("Semi-synthetic")
  if (family %in% natural_families)        return("Natural/Organic")
  if (family %in% additive_families)       return("Additive/Pigment")
  if (family %in% inorganic_families)      return("Inorganic")
  if (family %in% other_compound_families) return("Other")
  "Unknown"
}


#' Vectorized category classification
#'
#' @param families Character vector of material family names
#' @return Character vector of categories
classify_category_vec <- function(families) {
  vapply(families, classify_category, character(1), USE.NAMES = FALSE)
}


# Families that are typically compounded INTO a plastic: fillers (Mineral:
# CaCO3, talc, kaolin, BaSO4, silica), pigments (TiO2, iron oxides, organic
# pigments) and additives. When one instrument reports such a family and the
# other a plastic, both can be right about the same particle — e.g. Raman sees
# the strongly scattering TiO2 while FTIR sees the polymer around it.
filler_pigment_families <- c("Mineral", "Pigment", "Additive")

#' Is a pair "plastic on one side, filler/pigment/additive on the other"?
#'
#' @param fam_a,fam_b Character vectors of material families (same length)
#' @return Logical vector
is_filler_pigment_pair <- function(fam_a, fam_b) {
  plastic <- c(synthetic_families, semi_synthetic_families)
  (fam_a %in% plastic & fam_b %in% filler_pigment_families) |
    (fam_b %in% plastic & fam_a %in% filler_pigment_families)
}

# ---- Canonical polymer names ----
#
# Two levels are reported for every identification:
#   material_polymer -- the exact polymer, with the instruments' different
#                       spellings of the same polymer unified ("Polyethylene
#                       terephtalate", "PET" and "Poly(ethylene terephthalate)"
#                       are all PET; "Polybutylene terephthalate" stays PBT)
#   material_family  -- the family it belongs to (PBT -> PET family,
#                       chlorinated PE -> PE family; see default_polymer_families)
#
# Only true synonyms are unified here. Different grades stay different
# polymers (HDPE is not PE: they agree at family level, not exactly).
# Patterns are matched against the whole name in the flattened form used by
# the family rules (upper case, brackets removed, "POLY (" joined, dashes and
# commas as spaces). A name no pattern claims keeps its own flattened form.
default_polymer_synonyms <- list(
  PET   = c("^PET$", "^POLYETHYLENE TEREPHT?H?ALATE$"),   # also "terephtalate"
  PETG  = c("^PETG$", "^(GLYCOL MODIFIED|PET G|GLYCOL MODIFIED PET)$"),
  PBT   = c("^PBT$", "^POLYBUTYLENE TEREPHT?H?ALATE$"),
  PE    = c("^PE$", "^POLYETHYLENE$"),
  HDPE  = c("^HDPE$", "^HIGH DENSITY POLYETHYLENE$"),
  LDPE  = c("^LDPE$", "^LOW DENSITY POLYETHYLENE$"),
  LLDPE = c("^LLDPE$", "^LINEAR LOW DENSITY POLYETHYLENE$"),
  CPE   = c("^CPE$", "^CHLORINATED POLYETHYLENE$", "^POLYETHYLENE CHLORINATED$"),
  PP    = c("^PP$", "^POLYPRO$", "^POLYPROPYLENE$"),
  PS    = c("^PS$", "^POLYSTYRENE$"),
  PVC   = c("^PVC$", "^POLYVINYL CHLORIDE$"),
  PC    = c("^PC$", "^POLYCARBONATE$"),
  PA    = c("^PA$", "^POLYAMIDE$", "^NYLON$"),
  PA6   = c("^(PA|NYLON|POLYAMIDE) ?6$"),
  PA66  = c("^(PA|NYLON|POLYAMIDE) ?6 ?6$"),
  PA12  = c("^(PA|NYLON|POLYAMIDE) ?12$"),
  PMMA  = c("^PMMA$", "^POLY ?METHYL METHACRYLATE$"),
  PU    = c("^PU$", "^PUR$", "^POLYURETHANE$"),
  PTFE  = c("^PTFE$", "^POLYTETRAFLUOROETHYLENE$"),
  ABS   = c("^ABS$", "^ACRYLONITRILE BUTADIENE STYRENE$"),
  SAN   = c("^SAN$", "^STYRENE ACRYLONITRILE$"),
  EVA   = c("^EVA$", "^ETHYLENE VINYL ACETATE$", "^POLYETHYLENE CO VINYL ACETATE$"),
  POM   = c("^POM$", "^POLYOXYMETHYLENE$", "^POLYACETAL$"),
  PAN   = c("^PAN$", "^POLYACRYLONITRILE$"),
  PVA   = c("^PVA$", "^PVOH$", "^POLYVINYL ALCOHOL$"),
  PLA   = c("^PLA$", "^POLYLACTIC ACID$", "^POLYLACTIDE$"),
  PBAT  = c("^PBAT$", "^POLYBUTYLENE ADIPATE (CO )?TEREPHTHALATE$")
)

# Labels meaning "no identification": such a particle has no material to
# compare, so it never enters an agreement denominator.
unidentified_labels <- c("", "UNKNOWN", "UNIDENTIFIED", "NOT IDENTIFIED",
                         "NO MATCH", "N/A", "NA", "NONE")

#' TRUE where a material label carries no identification.
is_unidentified <- function(x) {
  is.na(x) | toupper(trimws(as.character(x))) %in% unidentified_labels
}

.polymer_key <- function(x) {
  x <- .flatten_for_rules(x)
  x <- gsub("[-_,/]+", " ", x)
  trimws(gsub("\\s+", " ", x))
}

#' Canonical (exact) polymer name for raw material labels.
#'
#' Tries the whole name, then, when the trailing bracket holds an abbreviation
#' ("Polycarbonate (PC)"), the name without it and the abbreviation itself. A
#' bracketed qualifier ("(naturally occurring)") is kept. Unidentified labels
#' return "UNKNOWN".
#'
#' @param names Character vector of raw material names
#' @param synonyms Named list: canonical name -> regex patterns
#' @return Character vector
canonical_polymer_vec <- function(names, synonyms = default_polymer_synonyms) {
  names <- as.character(names)
  out <- rep("UNKNOWN", length(names))
  u <- unique(names[!is_unidentified(names)])
  if (length(u) == 0) return(out)
  canon_one <- function(n) {
    n <- sub("\\s+lab bench\\s*$", "", n, ignore.case = TRUE)   # FTIR library suffix
    abbr <- regmatches(n, regexpr("\\(([A-Za-z0-9 ]+)\\)\\s*$", n))
    base <- trimws(sub("\\(([A-Za-z0-9 ]+)\\)\\s*$", "", n))
    # Only an abbreviation in the trailing bracket ("Polycarbonate (PC)") may
    # be dropped. A qualifier ("Polyamide (naturally occurring)",
    # "Polyethylene (chlorinated)") names another material: such a name keeps
    # its own flattened form and is not unified with the plain polymer.
    is_abbr <- length(abbr) == 1 && grepl("^\\([A-Z0-9]{1,8}\\)\\s*$", abbr)
    keys <- if (is_abbr) c(.polymer_key(n), .polymer_key(base), .polymer_key(gsub("[()]", "", abbr)))
            else .polymer_key(n)
    for (k in unique(keys)) {
      if (!nzchar(k)) next
      for (cn in names(synonyms))
        if (any(grepl(paste0("(?:", synonyms[[cn]], ")", collapse = "|"), k, perl = TRUE)))
          return(cn)
    }
    .polymer_key(n)
  }
  cu <- vapply(u, canon_one, character(1), USE.NAMES = FALSE)
  hit <- !is_unidentified(names)
  out[hit] <- cu[match(names[hit], u)]
  out
}

#' Add material_polymer and material_family columns to a particle table.
#'
#' @param df Data frame with a `material` column
#' @return df with the two columns added (or replaced)
annotate_materials <- function(df) {
  if (is.null(df) || !"material" %in% names(df)) return(df)
  df$material_polymer <- canonical_polymer_vec(df$material)
  df$material_family  <- ifelse(is_unidentified(df$material), "Unknown",
                                classify_family_vec(df$material))
  df
}

# Families that do not resolve a material well enough to call two
# identifications the same: "Unknown" (no rule recognises the name), the
# "Other polymer" catch-all (two different unlisted polymers both land there)
# and "Other compound" (a reference chemical: a drug, solvent, oil, reagent).
unresolved_families <- c("Unknown", "Other polymer", other_compound_families, mixed_family)

#' Do two family labels agree? (Same family, and a family that resolves.)
family_agrees <- function(fam_a, fam_b) {
  fam_a == fam_b & !fam_a %in% unresolved_families
}

#' Vectorized tiered agreement scoring
#'
#' Tiers, best first:
#'   Exact          — the same polymer (canonical_polymer_vec)
#'   Family         — different polymers of the same family (e.g. HDPE vs PE,
#'                    PBT vs PET)
#'   Filler/pigment — one side a plastic, the other a filler, pigment or
#'                    additive (see filler_pigment_families): compatible, not
#'                    a confirmation of the polymer
#'   Unresolved     — the comparison cannot be made from the names: either
#'                    name is not recognised by any family rule, either is a
#'                    reference chemical ("Other compound"), either is a
#'                    blend or lumped class ("Mixed"), or both fall
#'                    into the "Other polymer" catch-all as different
#'                    polymers. Needs human inspection; not an agreement and
#'                    not a disagreement. "Other compound": the Raman
#'                    libraries hold ~10 700 reference substances but almost
#'                    no natural fibres (one cotton, no wool, silk, linen or
#'                    lignin, ~12 native celluloses), so a natural particle
#'                    takes the best of thousands of small-molecule spectra
#'                    (field sample A: 79 of 108 FTIR-Raman pairs, essential
#'                    oils, esters, p-diaminobenzene, rutin at HQI 70-98).
#'                    Such a hit says what the particle is not in the
#'                    library, not what it is.
#'   Disagree       — anything else
#'
#' Primary agreement = Exact + Family ("family hit"); secondary = Exact.
#' Unidentified labels ("unknown", NA, ...) must be removed by the caller:
#' they are not scored at all.
#'
#' @param names_a,names_b Character vectors of raw material names
#' @param families Polymer family definitions
#' @param index Spectral-library index (get_spectral_library_index())
#' @return Character vector of tiers
score_tiered_agreement_vec <- function(names_a, names_b,
                                       families = default_polymer_families,
                                       index = get_spectral_library_index()) {
  fam_a <- classify_family_vec(names_a, families, index)
  fam_b <- classify_family_vec(names_b, families, index)
  pol_a <- canonical_polymer_vec(names_a)
  pol_b <- canonical_polymer_vec(names_b)

  result <- rep("Disagree", length(names_a))
  result[is_filler_pigment_pair(fam_a, fam_b)] <- "Filler/pigment"
  unresolved <- fam_a == "Unknown" | fam_b == "Unknown" |
                fam_a %in% other_compound_families | fam_b %in% other_compound_families |
                fam_a == mixed_family | fam_b == mixed_family |
                (fam_a == "Other polymer" & fam_b == "Other polymer")
  result[unresolved] <- "Unresolved"
  result[family_agrees(fam_a, fam_b)] <- "Family"
  # Exact: the same polymer name AND the same family. The family rules can
  # separate two names the polymer synonyms would unify; they decide.
  exact <- pol_a == pol_b & fam_a == fam_b &
    !is_unidentified(names_a) & !is_unidentified(names_b)
  result[exact] <- "Exact"
  result
}
