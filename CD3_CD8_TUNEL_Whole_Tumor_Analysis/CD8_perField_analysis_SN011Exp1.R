# =============================================================================
#  CD3 per-field analysis
#  Pools several CD3_perField_summary.csv files produced by
#  CD3_HDAB_perField_batch.ijm, filters out unusable fields, and plots.
#
#  WORKFLOW
#    1. Point INPUT_DIR at a folder that contains (at any depth) the
#       CD3_perField_summary.csv files from every run you want to pool.
#       Folder names are expected to read
#         <genotype>-<treatment>-<animal>-<genotype>-<treatment>-<animal>
#       one triplet per slide, e.g. Con-Con-1-Con-Con-2 or KO-SN011-3-KO-
#       SN011-4. The timestamped acquisition folders parse too, because the
#       timestamp is stripped first, but by default the design-named folders
#       win when both are present (see RUN_DIR_PREFERENCE).
#    2. Run the script once. It writes sample_key_TEMPLATE.csv listing every
#       run_id / Slide / ROI it found, and produces plots labelled by run.
#    3. Fill in Sample / Group / Replicate in that template, save it as
#       sample_key.csv in OUT_DIR, and run again. Everything is then grouped
#       and coloured by your experimental groups.
#
#  WHAT "FILTERING" MEANS HERE
#    Every field gets a set of ok_* flags and is kept only if all pass. The
#    first flag it fails is recorded in drop_reason, so the attrition plot and
#    table tell you exactly what you threw away and why. Nothing is deleted:
#    fields_all_annotated.csv keeps every field with its flags.
#
#  FIELDS AND TUMOURS THAT DID NOT DESTAIN
#    FILTER 6 removes fields swamped by non-specific DAB, and FILTER 6b
#    removes whole tumours where most of the usable fields are like that.
#    Both write their evidence out: destain_by_tumour.csv, the 02b / 02c
#    panels, and a QC_too_much_DAB folder holding whichever QC images the
#    macro saved for the fields that were dropped, one subfolder per tumour
#    and FAILED_ in front of the tumours that went as a unit. Check a handful
#    of those images before believing any of it.
#
#  A NOTE ON THE UNIT OF ANALYSIS
#    Fields within one tumour are pseudoreplicates. Field-level plots show the
#    spread, but group comparisons should use one number per tumour. The
#    per-sample summary gives two such numbers:
#      density_pooled   = sum(DAB_count) / sum(tissue area)  <- preferred
#      density_mean     = mean of the per-field densities
#    They differ because per-field densities over-weight fields with little
#    tissue. Use density_pooled unless you have a reason not to.
# =============================================================================


# -----------------------------------------------------------------------------
# 0. PACKAGES
# -----------------------------------------------------------------------------
.need <- c("readr", "dplyr", "tidyr", "tibble", "ggplot2")
.miss <- .need[!vapply(.need, requireNamespace, logical(1), quietly = TRUE)]
if (length(.miss)) {
  stop("Missing packages: ", paste(.miss, collapse = ", "),
       "\nInstall with:  install.packages(c(",
       paste0('"', .miss, '"', collapse = ", "), "))", call. = FALSE)
}
if (utils::packageVersion("ggplot2") < "3.4.0")
  stop("ggplot2 >= 3.4.0 is required (this script uses the 'linewidth' ",
       "aesthetic). Run install.packages(\"ggplot2\").", call. = FALSE)
suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(tibble)
  library(ggplot2)
})


# =============================================================================
# 1. CONFIG  -- everything you are likely to change lives in this block
# =============================================================================

INPUT_DIR  <- getwd()                        # searched recursively
OUT_DIR    <- file.path(getwd(), "Analysis")
CSV_PATTERN <- "CD3_perField_summary\\.csv$"

# --- calibration ------------------------------------------------------------
# Microns per pixel. Leave NA to use whatever calibration is in the TIFFs; the
# script reports what it found and converts from micron, mm, cm or inch.
#
# If the files carry no calibration the script does NOT stop: it works in
# pixel units instead and says so. Filtering and group comparisons are
# identical either way, because the pixel size is a constant multiplier across
# every field. Only the absolute cells/mm2 figure needs the real number.
#
# To get it: open one tile in Fiji and use Image > Show Info, or read it off
# the objective in Gen5. Set it here and re-run; nothing else changes.
UM_PER_PX_OVERRIDE <- NA_real_

# Set FALSE to make a missing calibration a hard error instead of falling back
# to pixel units.
ALLOW_PIXEL_UNITS <- TRUE

# --- what the brown chromogen is ---------------------------------------------
# Used in every plot title and axis label. Change to "CD8" if these CSVs came
# from a CD8 stain; nothing else in the script depends on it.
MARKER_NAME <- "CD3"

# --- experimental design ----------------------------------------------------
# Folder names in this experiment spell the design out in full, once for each
# slide on the scan:
#
#     genotype - treatment - animal - genotype - treatment - animal
#       Con    -    Con    -   1    -   Con    -    Con    -   2
#       KO     -   SN011   -   3    -   KO     -   SN011   -   4
#       Con    -   SN011   -   4    -   Con    -   SN011   -   A
#
# The first triplet is the slide in the first scan position, the second triplet
# the slide in the second; SLIDE_ORDER maps those positions onto the "Slide"
# values in the CSVs. Genotype is therefore read from the NAME, and the slide
# only decides which half of the name to read. That is the change from the
# previous experiment, where genotype was fixed by position (A1 = Con,
# B1 = KO). It has to change, because both slides in a folder can now carry the
# same genotype, as in "Con-Con-1-Con-Con-2", which no position rule can say.
SLIDE_ORDER <- c("A1", "B1")

# Tokens allowed in each slot of a triplet, matched case-insensitively. The
# animal slot takes any run of letters or digits, so "A" works as well as "4".
GENOTYPE_TOKENS  <- c("Con", "KO")
TREATMENT_TOKENS <- c("SN011", "SN-011", "SN_011", "SN 011", "Con", "Veh")

# Spelling variants collapse onto one label for plots and tables. Keys are
# lower case. Control folders in the previous experiment said "Veh" where these
# say "Con"; both mean untreated control, so both map to "Con" and the two
# experiments can be pooled. If they are not the same thing for you, change the
# "veh" entry to "Veh" - the group names below already cover either spelling.
GENOTYPE_ALIASES  <- c("con" = "Con", "ko" = "KO")
TREATMENT_ALIASES <- c("sn011" = "SN011", "sn-011" = "SN011",
                       "sn_011" = "SN011", "sn 011" = "SN011",
                       "con" = "Con", "veh" = "Con")

# The acquisition folders carry a timestamp and the marker in front of the
# design:
#     261118_095608_2026-11-18-CD3-Con-Con-1-Con-Con-2
# while the folders holding the images that were actually analysed are named
# for the design alone:
#     Con-Con-1-Con-Con-2
# This prefix is stripped before the name is read, so a CSV found under either
# kind of folder gives the same genotype / treatment / animal. Set to NA to
# switch stripping off.
RUN_NAME_PREFIX_STRIP <-
  "^[0-9]{6}[-_ ]+[0-9]{6}[-_ ]+[0-9]{4}-[0-9]{2}-[0-9]{2}[-_ ]+"

# Which folders the summary CSVs should be read from when BOTH kinds contain
# one, which would otherwise count the same fields twice as two "runs":
#   "clean" - the design-named folders (Con-Con-1-Con-Con-2)   <- this analysis
#   "acq"   - the timestamped acquisition folders
#   "all"   - everything found, no preference
# A design present in only one kind of folder is always kept, whatever this is
# set to, so "clean" cannot silently throw away a run that has no clean copy.
RUN_DIR_PREFERENCE <- "clean"

# Plot order of the groups. Anything not listed is appended alphabetically.
# Both spellings of the control arm are listed so that switching the "veh"
# alias above needs no edit here.
GROUP_LEVELS <- c("Con Con", "KO Con", "Con Veh", "KO Veh",
                  "Con SN011", "KO SN011")

# Axis order for the 2 x 2 plot.
GENOTYPE_LEVELS  <- c("Con", "KO")
TREATMENT_LEVELS <- c("Con", "Veh", "SN011")

# Used only if every group present is named here; otherwise ggplot's default
# palette takes over. Control in blues, SN011 in oranges, Con light / KO dark.
GROUP_COLOURS <- c("Con Con"   = "#9ecae1", "KO Con"   = "#2171b5",
                   "Con Veh"   = "#9ecae1", "KO Veh"   = "#2171b5",
                   "Con SN011" = "#fdae6b", "KO SN011" = "#d94801")

# --- FILTER 1: incomplete fields -------------------------------------------
# An "incomplete" field is one the tissue does not fill: tumour edge, off
# tissue, or blank glass. Tissue_pct_field is the percentage of the frame
# darker than the macro's tissue cutoff.
# Look at panel "Tissue_pct_field" in 01_qc_distributions before settling on a
# number. A bimodal histogram makes the choice obvious; a smooth one does not.
MIN_TISSUE_PCT_FIELD <- 15

# --- FILTER 2: low cellularity ----------------------------------------------
# Drops fields with no or very few haematoxylin+ nuclei, i.e. fields that are
# technically on tissue but contain no cells worth scoring (necrosis, stroma
# only, lumen). H_pct_tissue is the more robust of the two: nuclei in dense
# tumour touch each other, so H_count under-counts once they merge.
MIN_H_PCT_TISSUE <- 2
MIN_H_COUNT      <- 150

# --- FILTER 3: focus (optional) ---------------------------------------------
# Focus_sobel_mean is the mean Sobel edge magnitude; blurred fields score low.
# Leave NA to disable, then read the value off 01_qc_distributions.
FOCUS_MIN <- NA_real_

# --- FILTER 4: exposure outliers (optional) ---------------------------------
# Flags fields whose estimated background (BG_R/G/B) sits far from the median
# for their run, which usually means white balance failed on that tile.
# Units are grey levels. NA disables.
EXPOSURE_TOL <- NA_real_

# --- FILTER 5: too many T cells ---------------------------------------------
# Catches fields where something other than T cells went brown: fold lines,
# edge artefact, pigment, trapped chromogen. The cutoff is robust rather than
# fixed, computed on log1p(density) as  median + k * MAD.
# k = 5 is deliberately generous; lower it only after looking at the QC images
# for the fields it removes.
DAB_UPPER_K     <- 3
DAB_UPPER_SCOPE <- "global"      # "global", "run" or "sample"
DAB_ABS_MAX     <- Inf           # optional hard ceiling, cells per mm2

# --- FILTER 6: non-specific DAB (a section that did not destain) ------------
# Fields where the brown is everywhere instead of on the T cells. FILTER 5
# catches some of these as "too many T cells", but only once the haze breaks
# into countable objects; a smooth wash raises the DAB AREA and darkens the
# gaps between the cells while barely moving the count, which is what this
# filter looks at instead.
#
# THE METRICS, all per field. The last three come from the destain QC block in
# the macro; if these CSVs were made before that existed the columns are
# absent, and those three tests switch themselves off with a message.
#   dab_area_frac   DAB_pct_tissue: % of the tissue over the DAB threshold
#   dab_reject_pct  DAB_pct_rejected: % of that area the size and shape
#                   filters threw out. Haze makes big ragged blobs, so it runs
#                   high; real cells mostly survive their own filters
#   dab_haze_med    DAB_raw_med_tissue: median transmittance of the tissue on
#                   the DAB channel, before background subtraction. 255 is
#                   white. Real CD3+ cells are too small a share of the pixels
#                   to move a median, so this is close to a pure haze reading
#   dab_bg_gray     DAB_bg_gray: mean transmittance of the tissue that is NOT
#                   part of a detected object, i.e. the gaps between cells
#   dab_tint_pct    DAB_tinted_pct: % of tissue darker than the macro's tint
#                   cutoff
#
# Each enabled metric gets a cutoff that is the tighter of
#   - a robust batch cutoff: median +/- DESTAIN_K * MAD, on the log1p scale for
#     the right-skewed area metrics and on the raw scale for transmittances
#   - the absolute number set below, NA = no absolute cutoff
# A field is flagged once DESTAIN_MIN_HITS of them fire.
#
# READ THIS BEFORE TRUSTING IT. The robust half is relative: it finds the worst
# fields IN THIS BATCH. If the whole experiment destained badly there is
# nothing clean to compare against and it will flag almost nothing. That is
# what the absolute cutoffs are for; panel 02b shows you where to put them.
#
# AND READ THIS. dab_area_frac and dab_reject_pct rise with genuine T-cell
# infiltration as well as with haze, so on their own they can throw out the
# tumours with the most CD3 - which is the one error that would manufacture a
# result. The three haze metrics do not have that problem: they measure the
# tissue BETWEEN the objects, where a clean section is white however many T
# cells it holds. So once a macro run with the destain QC block exists, cut
# DESTAIN_METRICS down to the haze metrics:
#     DESTAIN_METRICS <- c("dab_haze_med", "dab_bg_gray", "dab_tint_pct")
# Until then the area metrics are all there is, so set DESTAIN_MIN_HITS <- 2,
# check 02c against the group labels, and look at the images.
DESTAIN_FILTER  <- TRUE
DESTAIN_METRICS <- c("dab_area_frac", "dab_haze_med", "dab_bg_gray",
                     "dab_tint_pct", "dab_reject_pct")
DESTAIN_K        <- 5      # 0 or NA = use the absolute cutoffs only
DESTAIN_SCOPE    <- "global"   # "global", "run" or "sample"
DESTAIN_MIN_N    <- 20     # fields needed before a robust cutoff is believed
DESTAIN_MIN_HITS <- 1      # metrics that must agree before a field is dropped

# Honour the macro's own per-field flag (DAB_destain_flag = too_much_DAB) as
# one more hit. Its cutoffs are fixed and within-field, so it catches a batch
# that failed as a whole, which the robust rule above cannot.
DESTAIN_USE_MACRO_FLAG <- FALSE

# Absolute cutoffs, NA = off. Transmittance runs 0 (black) to 255 (white), so
# the two transmittance entries are MINIMA: below them is too dark.
DAB_AREA_MAX_PCT   <- NA_real_
DAB_REJECT_MAX_PCT <- NA_real_
DAB_TINT_MAX_PCT   <- 70
DAB_HAZE_MED_MIN   <- NA_real_
DAB_BG_GRAY_MIN    <- 120

# --- FILTER 6b: whole tumours that did not destain --------------------------
# A tumour whose usable fields are mostly flagged is not a tumour with a few
# bad fields. The whole section is brown, the few fields that scraped under the
# cutoff are unlikely to be any cleaner, and every within-tumour rule further
# down has nothing clean left to measure against. Those tumours go as a unit.
#
# Two ways in, either is enough:
#   - at least this share of the tumour's usable fields are flagged
#   - the tumour's own MEDIAN sits outside a robust cutoff computed across the
#     other tumours' medians, on at least SAMPLE_DESTAIN_MIN_HITS metrics.
#     This is the one that catches a slide that is uniformly, mildly brown:
#     no single field is an outlier within the batch, but the tumour is.
SAMPLE_DESTAIN_MAX_FRAC    <- NA  # NA = off
SAMPLE_DESTAIN_MIN_N       <- 6   # tumours with fewer usable fields are safe
SAMPLE_DESTAIN_K           <- 5     # NA or 0 = off
SAMPLE_DESTAIN_MIN_SAMPLES <- 6     # tumours needed before that cutoff is used
SAMPLE_DESTAIN_MIN_HITS    <- 2     # metrics that must agree

# --- QC images for the fields FILTER 6 removes ------------------------------
# The macro writes a QC image for every Nth field, and for every field its own
# destain block flagged. This copies whichever of those belong to a dropped
# field into OUT_DIR/<DESTAIN_QC_DIRNAME>, one subfolder per tumour. Nothing is
# moved or deleted, so the macro's own QC folders stay as they were.
#
# Fields with no saved image are still listed in too_much_DAB_fields.csv, with
# the file name of their red channel, so you can open them yourself. To get an
# image for every one of them, re-run the macro on the affected folders with
# "Save RGB + DAB mask for EVERY flagged field" ticked.
COLLECT_DESTAIN_QC    <- TRUE
DESTAIN_QC_DIRNAME    <- "QC_too_much_DAB"
DESTAIN_QC_MAX_IMAGES <- 500   # cap, worst fields first

# --- plotting ---------------------------------------------------------------
# Boxplot y-axis is clipped at this quantile of the kept data so that a few
# extreme fields do not flatten everything else. Points are not removed.
Y_CLIP_QUANTILE <- 0.995
PLOT_WIDTH  <- 11
PLOT_HEIGHT <- 7

# --- outlier analysis, within each tumour -----------------------------------
# Run on dab_per_h_area, on the fields that already passed every filter above.
# Every result is then reported twice, with and without the flagged fields, so
# you can see whether a conclusion depends on the removal.
#
# METHOD
#   "esd"   generalized ESD / Rosner test. A real test with a significance
#           level, and it decides for itself how many outliers there are.
#           Assumes the bulk is roughly normal, which is why OUTLIER_LOG
#           matters. Weak when a large share of fields are exactly zero,
#           because the zero spike inflates the SD and makes it conservative.
#   "tukey" Q3 + mult * IQR. Distribution-free, so it survives the zero spike;
#           not a test, and the multiplier is a convention rather than a level.
#   "mad"   median + k * MAD. Most robust of the three, but returns nothing
#           when more than half the fields are identical (e.g. all zero).
#   "none"  skip it; the "with" and "without" results are then identical.
OUTLIER_METHOD <- "esd"

# "upper" flags only unusually HIGH fields. That is the right default here:
# high outliers are the false-positive brown (folds, edge, pigment), whereas
# fields with genuinely few T cells are real biology and dropping them would
# bias every group upwards. "both" also flags unusually low fields.
OUTLIER_TAIL <- "upper"

# log1p before testing. Per-field densities are strongly right-skewed, and on
# the raw scale almost any symmetric rule flags the whole upper tail.
OUTLIER_LOG <- TRUE

# Build the reference distribution only from fields that contain at least one
# object. Strongly recommended for an upper-tail analysis: a field with zero
# objects cannot be a high outlier, and a spike of such fields inflates the SD
# enough to mask real artifacts from the test.
OUTLIER_DROP_ZEROS <- TRUE

OUTLIER_ALPHA      <- 0.4   # "esd" only: significance level
OUTLIER_TUKEY_MULT <- 0.5    # "tukey" only: 1.5 = standard, 3 = far out
OUTLIER_MAD_K      <- 3      # "mad" only
OUTLIER_MIN_N      <- 15     # tumours with fewer kept fields are left alone
OUTLIER_MAX_FRAC   <- 0.10   # never flag more than this share of a tumour

# --- optional group test ----------------------------------------------------
# Runs on ONE value per tumour (density_pooled), never on fields.
RUN_GROUP_TEST <- FALSE


# =============================================================================
# 1b. FOLDER NAMES
#     Everything that turns a folder name into run_id / genotype / treatment /
#     animal. It sits ahead of section 2 because the CSV collection below also
#     needs to know which design a folder names.
# =============================================================================

# ImageJ writes its CSV in the platform code page, not UTF-8. When the pixel
# size override is set, ImageJ rewrites the unit "um" as "<micro sign>m", and
# on Windows that micro sign is the single byte 0xB5 - not valid UTF-8. Any
# later call to trimws(), tolower() or grepl() on such a string errors with
# "input string 1 is invalid UTF-8", so broken strings are repaired on read.
safe_utf8 <- function(x) {
  if (!is.character(x)) return(x)
  ok <- is.na(x) | validUTF8(x)
  if (all(ok)) return(x)
  # the usual culprit is a Windows-1252 / Latin-1 byte
  x[!ok] <- iconv(x[!ok], from = "windows-1252", to = "UTF-8", sub = "?")
  still <- !is.na(x) & !validUTF8(x)
  if (any(still)) x[still] <- iconv(x[still], from = "", to = "UTF-8", sub = "")
  x
}

# run_id: the folder the CSV came from, skipping generic output folder names
GENERIC_DIRS <- c("out", "output", "outputs", "results", "result",
                  "analysis", "qc", "qc_images", "csv", "data",
                  "images", "image", "tif", "tiff", "tiffs", "export",
                  "exports")
derive_run_id <- function(path) {
  parts <- strsplit(dirname(normalizePath(path, winslash = "/", mustWork = FALSE)),
                    "/", fixed = TRUE)[[1]]
  parts <- parts[nzchar(parts)]
  if (!length(parts)) return("run")
  i <- length(parts)
  while (i > 1 && tolower(parts[i]) %in% GENERIC_DIRS) i <- i - 1
  parts[i]
}

# --- the design grammar -----------------------------------------------------
SEP_RX <- "[-_ .]+"                    # what separates the parts of a name

# One alternation per slot, longest token first so that "SN-011" is tried
# before "SN011" and neither is nibbled at by a shorter alternative.
alt_rx <- function(v) {
  v <- v[order(-nchar(v))]
  # tokens are plain text; the only regex metacharacter likely to appear is "."
  v <- vapply(v, function(t) gsub(".", "[.]", t, fixed = TRUE), character(1),
              USE.NAMES = FALSE)
  paste0("(?:", paste(v, collapse = "|"), ")")
}

.block_rx <- paste0("(", alt_rx(GENOTYPE_TOKENS),  ")", SEP_RX,
                    "(", alt_rx(TREATMENT_TOKENS), ")", SEP_RX,
                    "([A-Za-z0-9]+)")
.two_block_rx <- paste0("^", .block_rx, SEP_RX, .block_rx, "$")
.one_block_rx <- paste0("^", .block_rx, "$")
.geno_start_rx <- paste0("^", alt_rx(GENOTYPE_TOKENS), "(?:", SEP_RX, "|$)")

# Strip the acquisition prefix, so "261118_095608_2026-11-18-CD3-Con-Con-1-
# Con-Con-2" and "Con-Con-1-Con-Con-2" are read as the same design.
design_name <- function(x) {
  x <- trimws(safe_utf8(ifelse(is.na(x), "", x)))
  if (!is.na(RUN_NAME_PREFIX_STRIP))
    x <- sub(RUN_NAME_PREFIX_STRIP, "", x, perl = TRUE)
  geno_first <- function(z) grepl(.geno_start_rx, z, ignore.case = TRUE,
                                  perl = TRUE)
  # Whatever is left may still start with the marker ("CD3-"), or with a date
  # if the timestamp above was spelled differently. Leading tokens come off one
  # at a time, but only as far as it takes to uncover a genotype label: a name
  # that never carried a prefix is therefore returned exactly as it is, rather
  # than having its first real field eaten.
  y <- x
  for (i in 1:4) {
    if (geno_first(y)) break
    z <- sub(paste0("^[A-Za-z0-9]+", SEP_RX), "", y, perl = TRUE)
    if (identical(z, y) || !nzchar(z)) break
    y <- z
  }
  trimws(if (geno_first(y)) y else x)
}

# Split a design name into one triplet per slide. mode is "two" for the usual
# two-slide folder, "one" when a single triplet describes both slides, and
# "none" when the name does not fit the grammar at all.
parse_design <- function(nm) {
  d <- design_name(nm)
  m <- regmatches(d, regexec(.two_block_rx, d, ignore.case = TRUE,
                             perl = TRUE))[[1]]
  if (length(m) == 7L)
    return(list(mode = "two", design = d, blocks = list(m[2:4], m[5:7])))
  m <- regmatches(d, regexec(.one_block_rx, d, ignore.case = TRUE,
                             perl = TRUE))[[1]]
  if (length(m) == 4L)
    return(list(mode = "one", design = d, blocks = list(m[2:4])))
  list(mode = "none", design = d, blocks = list())
}

# token -> display label; an unknown token is kept as written
map_alias <- function(x, tbl) {
  y <- unname(tbl[tolower(x)])
  ifelse(is.na(y), x, y)
}

# --- loose fallback, for names the grammar does not fit ---------------------
# Only used when parse_design() returns "none". It never stops the script: a
# tumour it cannot read comes out NA and is reported, to be fixed either by
# adding a token above or by editing sample_key.csv.
strip_design_tokens <- function(txt) {
  for (p in c(GENOTYPE_TOKENS, TREATMENT_TOKENS))
    txt <- gsub(paste0("(^|[^A-Za-z0-9])", p, "([^A-Za-z0-9]|$)"), "\\1 \\2",
                txt, ignore.case = TRUE, perl = TRUE)
  txt
}

# Last animal-looking token: a run of digits, or a letter standing on its own.
extract_animal <- function(txt) {
  txt <- strip_design_tokens(ifelse(is.na(txt), "", txt))
  m <- regmatches(txt, gregexpr("[0-9]+|(?<![A-Za-z0-9])[A-Za-z](?![A-Za-z0-9])",
                                txt, perl = TRUE))[[1]]
  if (!length(m)) NA_character_ else m[length(m)]
}

# The one token of its kind named anywhere in the text; NA if none or several.
loose_token <- function(txt, tokens, aliases) {
  txt <- ifelse(is.na(txt), "", txt)
  hit <- vapply(tokens, function(t)
    grepl(paste0("(^|[^A-Za-z0-9])", t, "([^A-Za-z0-9]|$)"), txt,
          ignore.case = TRUE, perl = TRUE), logical(1))
  if (sum(hit) != 1L) return(NA_character_)
  map_alias(tokens[hit][1], aliases)
}

# --- one tumour's design ----------------------------------------------------
# Returns a one-row tibble, so the whole distinct-tumour table can be built by
# binding these together.
slide_design <- function(run, slide) {
  p   <- parse_design(run)
  idx <- match(slide, SLIDE_ORDER)
  blk <- NULL
  mode <- p$mode
  if (p$mode == "two") {
    if (!is.na(idx) && idx <= length(p$blocks)) blk <- p$blocks[[idx]]
    else mode <- "slide_not_in_order"
  } else if (p$mode == "one") {
    blk <- p$blocks[[1]]                       # one triplet covers both slides
  }
  if (is.null(blk))
    return(tibble(design_id = p$design, parse_mode = mode,
                  segment_whole = p$design,
                  Genotype_auto  = loose_token(p$design, GENOTYPE_TOKENS,
                                               GENOTYPE_ALIASES),
                  Treatment_auto = loose_token(p$design, TREATMENT_TOKENS,
                                               TREATMENT_ALIASES),
                  Animal_auto    = extract_animal(p$design)))
  tibble(design_id = p$design, parse_mode = mode,
         segment_whole  = paste(blk, collapse = "-"),
         Genotype_auto  = map_alias(blk[1], GENOTYPE_ALIASES),
         Treatment_auto = map_alias(blk[2], TREATMENT_ALIASES),
         Animal_auto    = blk[3])
}


# =============================================================================
# 2. READ
# =============================================================================
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

csv_files <- list.files(INPUT_DIR, pattern = CSV_PATTERN,
                        recursive = TRUE, full.names = TRUE)
if (!length(csv_files))
  stop("No files matching '", CSV_PATTERN, "' under:\n  ", INPUT_DIR, call. = FALSE)

# ---- one copy of each design ------------------------------------------------
# A design that sits in both an acquisition folder and a design-named folder
# would otherwise be read twice, as two unrelated runs, and the same animal
# would appear twice in every plot. Prefer one kind and drop the other, but
# only for designs that really are present in both.
if (!identical(RUN_DIR_PREFERENCE, "all")) {
  if (!RUN_DIR_PREFERENCE %in% c("clean", "acq", "all"))
    stop("RUN_DIR_PREFERENCE must be 'clean', 'acq' or 'all'.", call. = FALSE)
  .run    <- vapply(csv_files, derive_run_id, character(1), USE.NAMES = FALSE)
  .design <- vapply(.run, design_name, character(1), USE.NAMES = FALSE)
  .clean  <- .run == .design           # folder named for the design alone
  keep_kind <- if (RUN_DIR_PREFERENCE == "clean") .clean else !.clean
  drop <- !keep_kind & .design %in% .design[keep_kind]
  if (any(drop)) {
    message("\nSame design found in two kinds of folder. Keeping the ",
            if (RUN_DIR_PREFERENCE == "clean") "design-named"
            else "timestamped acquisition",
            " copy and skipping ", sum(drop), " file(s):")
    print(data.frame(skipped_run = .run[drop], design = .design[drop]),
          row.names = FALSE)
    csv_files <- csv_files[!drop]
  }
}

message("Found ", length(csv_files), " summary file(s).")

# Columns that must be numeric. Everything is read as text first so that an
# all-empty ROI column cannot be guessed as logical, and so that the "NaN"
# strings ImageJ writes become NA rather than breaking the column type.
NUM_COLS <- c(
  "Field", "Width_px", "Height_px", "Pixel_size", "Pixel_area_unit2",
  "BG_R", "BG_G", "BG_B", "Gray_mean", "Gray_SD",
  "Focus_sobel_mean", "Focus_sobel_SD",
  "Padding_px", "Tissue_px", "Tissue_area", "Tissue_pct_field",
  "H_count", "H_per_mm2_tissue", "H_pos_px", "H_pos_area", "H_pct_tissue",
  "H_mean_gray_tissue", "H_est_from_area",
  "DAB_count", "DAB_per_mm2_tissue", "DAB_pos_px", "DAB_pos_area",
  "DAB_pct_tissue", "DAB_mean_gray_tissue", "DAB_est_from_area",
  "DAB_pct_of_H_area", "DAB_per_100_H",
  # written by the macro but missing from this list until the destain filter
  # was added, so they used to arrive as text and could not be filtered on
  "H_filt_px", "H_filt_area", "H_pct_rejected", "H_mean_circ",
  "DAB_filt_px", "DAB_filt_area", "DAB_pct_rejected", "DAB_mean_circ",
  # destain QC, measured before background subtraction
  "H_raw_mean_tissue", "H_raw_med_tissue", "H_tinted_pct",
  "H_bg_gray", "H_pos_gray", "H_contrast",
  "DAB_raw_mean_tissue", "DAB_raw_med_tissue", "DAB_tinted_pct",
  "DAB_bg_gray", "DAB_pos_gray", "DAB_contrast",
  "WB_pct", "WB_target", "Tissue_cutoff", "Thr_H", "Thr_DAB", "Rolling_ball",
  "H_min_um2", "H_max_um2", "DAB_min_um2", "DAB_max_um2",
  "H_min_circ", "H_max_circ", "DAB_min_circ", "DAB_max_circ",
  "Tint_cutoff", "Flag_med_cut", "Flag_tint_cut", "Flag_bg_cut",
  "Flag_dab_area_cut", "Flag_rejected_cut"
)

# derive_run_id() and safe_utf8() are defined in section 1b, above.

read_one <- function(path) {
  d <- readr::read_csv(path, na = c("", "NA", "NaN", "nan", "Infinity", "-Infinity"),
                       col_types = readr::cols(.default = readr::col_character()),
                       progress = FALSE)
  if (!nrow(d)) {
    warning("Empty file skipped: ", path, call. = FALSE)
    return(NULL)
  }
  d %>%
    select(-matches("^\\.\\.\\.[0-9]+$")) %>%          # ImageJ row-index column
    mutate(across(where(is.character), safe_utf8)) %>%
    mutate(across(any_of(NUM_COLS), as.numeric)) %>%
    mutate(csv_path = path, run_id = derive_run_id(path), .before = 1)
}

fields_raw <- bind_rows(lapply(csv_files, read_one))

required <- c("Slide", "Tissue_pct_field", "H_count", "H_pct_tissue",
              "DAB_count", "Tissue_px")
missing_cols <- setdiff(required, names(fields_raw))
if (length(missing_cols))
  stop("These columns are missing from the input CSVs: ",
       paste(missing_cols, collapse = ", "),
       "\nAre these really CD3_perField_summary.csv files?", call. = FALSE)

# show the run_id mapping, and the design name read out of it, so that both
# can be sanity-checked against the folders on disk
message("\nrun_id mapping:")
fields_raw %>%
  count(run_id, csv_path, name = "n_fields") %>%
  mutate(design = vapply(run_id, design_name, character(1), USE.NAMES = FALSE)) %>%
  select(run_id, design, n_fields, csv_path) %>%
  arrange(design, run_id) %>%
  as.data.frame() %>%
  print(row.names = FALSE)


# =============================================================================
# 3. IDENTITY AND CALIBRATION
# =============================================================================
for (cc in c("ROI", "Folder", "Unit", "Field_key", "File_R",
             "DAB_destain_flag", "DAB_destain_why")) {
  if (!cc %in% names(fields_raw)) fields_raw[[cc]] <- NA_character_
}
for (cc in c("BG_R", "BG_G", "BG_B", "Focus_sobel_mean", "Tissue_area",
             "H_per_mm2_tissue", "DAB_per_mm2_tissue",
             # destain QC; absent from CSVs made before the macro measured it
             "DAB_pct_tissue", "DAB_pos_px", "DAB_pct_rejected",
             "DAB_raw_med_tissue", "DAB_bg_gray", "DAB_tinted_pct",
             "DAB_contrast", "DAB_pos_gray")) {
  if (!cc %in% names(fields_raw)) fields_raw[[cc]] <- NA_real_
}

# Convert whatever unit ImageJ found in the TIFF into microns per pixel.
# The macro only accepted microns, so it wrote NaN densities for anything else.
# Gen5 TIFFs often carry just a DPI-style resolution tag, which ImageJ reports
# as "inch" - that is still a real calibration and is used here. "pixel" means
# the file carried no calibration at all.
unit_to_um <- function(u) {
  # repaired again here, so the function is safe to call on any source
  u <- safe_utf8(ifelse(is.na(u), "", u))
  u <- tolower(trimws(u))
  dplyr::case_when(
    grepl("micron", u)               ~ 1,
    u == "um"                        ~ 1,
    # catches the micro-sign spellings without putting a non-ASCII character
    # in this file, which would not survive every Windows locale
    nchar(u) == 2 & substr(u, 2, 2) == "m" &
      !(u %in% c("mm", "cm", "nm", "km", "dm", "pm", "fm")) ~ 1,
    u == "nm"                        ~ 1e-3,
    u == "mm"                        ~ 1e3,
    u == "cm"                        ~ 1e4,
    u == "m"                         ~ 1e6,
    u %in% c("inch", "inches", "in") ~ 25400,
    TRUE                             ~ NA_real_
  )
}

fields <- fields_raw %>%
  mutate(
    Slide = ifelse(is.na(Slide) | Slide == "", "NA", Slide),
    ROI   = ifelse(is.na(ROI) | ROI == "", NA_character_, ROI),
    # one tumour = one run x one slide x one ROI (A1 and B1 are never pooled)
    sample_id = paste0(run_id, "_", Slide,
                       ifelse(is.na(ROI), "", paste0("_", ROI))),
    um_per_px_file = Pixel_size * unit_to_um(Unit),
    um_per_px = if (!is.na(UM_PER_PX_OVERRIDE)) {
      rep(UM_PER_PX_OVERRIDE, dplyr::n())
    } else {
      um_per_px_file
    }
  )

# ---- report what calibration, if any, came out of the files ----------------
message("\ncalibration found in the TIFFs:")
fields %>%
  count(run_id, Unit, Pixel_size, um_per_px_file, name = "n_fields") %>%
  as.data.frame() %>%
  print(row.names = FALSE)

# A real objective sits somewhere around 0.1-4 um/pixel. A value far outside
# that usually means the TIFF carried a default 72 dpi tag rather than a true
# calibration, which would silently scale every density.
odd <- fields %>%
  filter(is.finite(um_per_px_file),
         um_per_px_file < 0.05 | um_per_px_file > 10) %>%
  distinct(run_id, Unit, Pixel_size, um_per_px_file)
if (nrow(odd)) {
  warning("The calibration in these files implies an implausible pixel size ",
          "for a microscope objective. Check it before using absolute ",
          "densities, or set UM_PER_PX_OVERRIDE.", call. = FALSE)
  print(as.data.frame(odd), row.names = FALSE)
}

# ---- the size filters the macro actually applied ---------------------------
# The macro converts its object-size limits from um^2 into pixels by dividing
# by the pixel area. On an uncalibrated file the pixel area is 1, so "15 um^2"
# was applied as "15 px^2" - far more permissive than intended, which lets
# small noise specks be counted as cells. Setting the macro's own pixel size
# override and re-running is the only way to fix this; it cannot be repaired
# from the CSV, because the rejected and accepted objects are already decided.
if (all(c("Pixel_area_unit2", "DAB_min_um2") %in% names(fields))) {
  uncal <- fields %>%
    filter(abs(Pixel_area_unit2 - 1) < 1e-9) %>%
    distinct(run_id, DAB_min_um2, H_min_um2)
  if (nrow(uncal)) {
    message("\n*** The macro ran on uncalibrated images. ***")
    message("Its size limits were therefore applied in PIXELS, not um^2:")
    print(as.data.frame(uncal %>%
            rename(DAB_min_applied_px = DAB_min_um2,
                   H_min_applied_px   = H_min_um2)), row.names = FALSE)
    if (!is.na(UM_PER_PX_OVERRIDE)) {
      message("At ", UM_PER_PX_OVERRIDE, " um/px those limits correspond to ",
              signif(unique(uncal$DAB_min_um2)[1] * UM_PER_PX_OVERRIDE^2, 3),
              " um^2 (DAB) and ",
              signif(unique(uncal$H_min_um2)[1] * UM_PER_PX_OVERRIDE^2, 3),
              " um^2 (H), against the ", unique(uncal$DAB_min_um2)[1],
              " and ", unique(uncal$H_min_um2)[1], " um^2 you asked for.")
    }
    message("Counts from this run are usable for the pipeline check, but set ",
            "the macro's\npixel size override and re-run before reporting them.")
  }
}

# ---- choose the denominator for every density in this script ---------------
have_cal <- any(is.finite(fields$um_per_px))

if (have_cal) {
  if (any(!is.finite(fields$um_per_px)))
    warning("Some fields have no pixel calibration; their densities will be NA.",
            call. = FALSE)
  fields <- fields %>% mutate(tissue_norm   = Tissue_px * um_per_px^2 / 1e6,
                              h_area_norm   = H_pos_px  * um_per_px^2 / 1e6)
  DENSITY_DENOM <- "mm2"
} else {
  if (!ALLOW_PIXEL_UNITS)
    stop("No pixel calibration in any input file. Set UM_PER_PX_OVERRIDE in ",
         "the config block, or set ALLOW_PIXEL_UNITS <- TRUE to work in ",
         "pixel units.", call. = FALSE)
  message("\n------------------------------------------------------------------")
  message("No pixel calibration in any input file.")
  message("Continuing in PIXEL UNITS: densities are per 10^6 pixels of tissue.")
  message("Every filter and every group comparison is unaffected, because a")
  message("pixel size is a constant multiplier applied to all fields equally.")
  message("Only the absolute numbers are not yet in cells/mm2. To fix that,")
  message("set UM_PER_PX_OVERRIDE and re-run; nothing else has to change.")
  message("------------------------------------------------------------------")
  fields <- fields %>% mutate(tissue_norm   = Tissue_px / 1e6,
                              h_area_norm   = H_pos_px  / 1e6)
  DENSITY_DENOM <- "10^6 px"
}

DENSITY_LAB   <- paste0(MARKER_NAME, "+ cells per ", DENSITY_DENOM, " of tissue")
H_DENSITY_LAB <- paste0("haematoxylin+ objects per ", DENSITY_DENOM)
HNORM_LAB     <- paste0(MARKER_NAME, "+ cells per ", DENSITY_DENOM,
                        " of haematoxylin+ area")

# Densities are recomputed from the counts rather than taken from the macro's
# own columns, so the two can never disagree.
fields <- fields %>%
  mutate(dab_density = DAB_count / tissue_norm,
         h_density   = H_count   / tissue_norm,
         # Counts normalised to haematoxylin+ AREA rather than to total tissue
         # area. This is the better denominator wherever a field contains a lot
         # of acellular tissue (fat, oedema, lumen, necrosis): those pixels are
         # inside the tissue mask and so dilute dab_density, but they carry no
         # haematoxylin and so do not dilute this. Area is used rather than
         # H_count because nuclei merge in dense tumour and the count saturates.
         h_area_norm = ifelse(H_pos_px > 0, h_area_norm, NA_real_),
         dab_per_h_area = DAB_count / h_area_norm)

# ---- destain QC metrics, under short names ---------------------------------
# Short names so that FILTER 6 reads the same whether or not the macro that
# wrote these CSVs had the destain QC block in it. Anything it could not
# measure is NA here and its test is skipped, never silently passed.
fields <- fields %>%
  mutate(
    dab_area_frac  = DAB_pct_tissue,
    dab_reject_pct = DAB_pct_rejected,
    dab_haze_med   = DAB_raw_med_tissue,
    dab_bg_gray    = DAB_bg_gray,
    dab_tint_pct   = DAB_tinted_pct,
    dab_contrast   = DAB_contrast,
    # mean area of one detected DAB object. A haze that breaks into a handful
    # of large confluent blobs shows up here and nowhere else.
    dab_px_per_obj = ifelse(is.finite(DAB_count) & DAB_count > 0,
                            DAB_pos_px / DAB_count, NA_real_),
    macro_destain_flag = !is.na(DAB_destain_flag) &
      toupper(trimws(DAB_destain_flag)) == "TOO_MUCH_DAB"
  )


# =============================================================================
# 4. SAMPLE KEY
# =============================================================================
key_path      <- file.path(OUT_DIR, "sample_key.csv")
template_path <- file.path(OUT_DIR, "sample_key_TEMPLATE.csv")

# --- derive genotype / treatment / animal for every tumour ------------------
# Done on the distinct tumour list, which is a handful of rows, then joined.
# The parsing itself lives in section 1b; all that happens here is one call per
# tumour, plus the checks on what came back.
auto <- fields %>%
  distinct(run_id, Slide, ROI) %>%
  arrange(run_id, Slide, ROI)

auto <- bind_cols(
  auto,
  bind_rows(lapply(seq_len(nrow(auto)),
                   function(i) slide_design(auto$run_id[i], auto$Slide[i])))
) %>%
  mutate(
    Group_auto = ifelse(is.na(Genotype_auto) | is.na(Treatment_auto),
                        NA_character_,
                        paste(Genotype_auto, Treatment_auto)),
    Sample_auto = ifelse(is.na(Group_auto), NA_character_,
                         paste0(Group_auto,
                                ifelse(is.na(Animal_auto), "",
                                       paste0(" ", Animal_auto))))
  )

message("\nautomatic group assignment (folder name -> genotype / treatment / ",
        "animal,\nslide position -> which half of the name):")
auto %>%
  select(design_id, Slide, ROI, Genotype_auto, Treatment_auto, Animal_auto,
         Group_auto, parse_mode) %>%
  as.data.frame() %>%
  print(row.names = FALSE)

message("\ntumours per genotype x treatment:")
auto %>%
  count(Genotype_auto, Treatment_auto, name = "n_tumours") %>%
  as.data.frame() %>%
  print(row.names = FALSE)

unassigned <- auto %>% filter(is.na(Group_auto))
if (nrow(unassigned)) {
  warning("Could not assign a group to ", nrow(unassigned), " tumour(s). ",
          "The folder name did not fit genotype-treatment-animal twice over. ",
          "Fix it in sample_key.csv, or add the spelling to GENOTYPE_TOKENS / ",
          "TREATMENT_TOKENS.", call. = FALSE)
  print(as.data.frame(unassigned %>%
          select(run_id, design_id, Slide, parse_mode)), row.names = FALSE)
}

# --- did the folder names behave? -------------------------------------------
# Each of these means the name could not be read the way the design intends,
# so the group behind it is a guess until the name or the key is fixed.
bad <- auto %>% filter(parse_mode != "two")
if (nrow(bad)) {
  msgs <- c(
    one = paste("only one genotype-treatment-animal triplet, so both slides",
                "were given the same design"),
    slide_not_in_order = paste("a Slide value that is not in SLIDE_ORDER, so",
                               "neither half of the name could be assigned"),
    none = paste("a name that does not fit the grammar at all; the loose",
                 "fallback was used"))
  warning("The design could not be read cleanly for ", nrow(bad),
          " tumour(s). Reasons follow; check them before trusting the groups.",
          call. = FALSE)
  print(as.data.frame(bad %>%
          mutate(reason = unname(msgs[parse_mode])) %>%
          select(run_id, Slide, parse_mode, reason)), row.names = FALSE)
}

# One animal should appear on one slide. A repeat means two folders name the
# same mouse, or an animal number was mistyped. Counted over slides rather than
# rows, so several ROIs cut from one slide do not look like a clash.
dup_animal <- auto %>%
  filter(!is.na(Sample_auto)) %>%
  distinct(Sample_auto, run_id, Slide) %>%
  count(Sample_auto, name = "n_slides") %>%
  filter(n_slides > 1)
if (nrow(dup_animal)) {
  warning("These animals are named by more than one slide. Unless that is ",
          "deliberate, one of the folders is misnamed - which would also put ",
          "the same mouse in two groups.", call. = FALSE)
  print(as.data.frame(
    auto %>% filter(Sample_auto %in% dup_animal$Sample_auto) %>%
      select(Sample_auto, run_id, Slide, ROI) %>% arrange(Sample_auto)),
    row.names = FALSE)
}

fields <- left_join(fields, auto, by = c("run_id", "Slide", "ROI"))

# --- sample key, which overrides anything derived above ---------------------
if (!file.exists(key_path)) {
  auto %>%
    transmute(run_id, Slide, ROI,
              Sample = Sample_auto, Group = Group_auto,
              Replicate = Animal_auto, Include = "yes") %>%
    readr::write_csv(template_path, na = "")
  message("\nWrote a sample key template, pre-filled with the assignment above:\n  ",
          template_path,
          "\nIt is only needed if something there is wrong. To override, correct ",
          "it and\nsave as 'sample_key.csv' in the same folder.")
  for (cc in c("Sample", "Group", "Replicate", "Include")) fields[[cc]] <- NA_character_
} else {
  key <- readr::read_csv(key_path, na = c("", "NA"),
                         col_types = readr::cols(.default = readr::col_character()),
                         progress = FALSE) %>%
    select(any_of(c("run_id", "Slide", "ROI", "Sample", "Group",
                    "Replicate", "Include")))
  if (!all(c("run_id", "Slide") %in% names(key)))
    stop("sample_key.csv must contain at least run_id and Slide columns.",
         call. = FALSE)
  if (!"ROI" %in% names(key)) key$ROI <- NA_character_
  key <- key %>% mutate(ROI = ifelse(is.na(ROI) | ROI == "", NA_character_, ROI))

  dup <- key %>% count(run_id, Slide, ROI) %>% filter(n > 1)
  if (nrow(dup))
    stop("sample_key.csv has duplicate run_id/Slide/ROI rows:\n",
         paste(utils::capture.output(as.data.frame(dup)), collapse = "\n"),
         call. = FALSE)

  fields <- left_join(fields, key, by = c("run_id", "Slide", "ROI"))
  message("\nLoaded sample key: ", key_path, " (overrides the automatic assignment)")
}

# a user-supplied key may omit some of these columns entirely
for (cc in c("Sample", "Group", "Replicate", "Include")) {
  if (!cc %in% names(fields)) fields[[cc]] <- NA_character_
}

blank_to_na <- function(x) ifelse(is.na(x) | trimws(x) == "", NA_character_, x)

fields <- fields %>%
  mutate(
    Genotype  = coalesce(blank_to_na(Genotype_auto), NA_character_),
    Treatment = coalesce(blank_to_na(Treatment_auto), NA_character_),
    Animal    = coalesce(blank_to_na(Replicate), blank_to_na(Animal_auto)),
    # Fallback labels use the stripped design name rather than run_id, so that
    # a tumour whose design could not be read is still legible on a plot
    # instead of carrying a 50-character acquisition folder name.
    group_lab = coalesce(blank_to_na(Group), blank_to_na(Group_auto),
                         blank_to_na(design_id), run_id),
    sample_lab = coalesce(blank_to_na(Sample), blank_to_na(Sample_auto),
                          paste0(design_id, "_", Slide,
                                 ifelse(is.na(ROI), "", paste0("_", ROI))),
                          sample_id),
    include_ok = is.na(Include) |
      toupper(Include) %in% c("Y", "YES", "TRUE", "T", "1", "")
  )

# --- order groups, and order tumours within their group ---------------------
present_groups <- sort(unique(fields$group_lab))
group_order <- c(intersect(GROUP_LEVELS, present_groups),
                 setdiff(present_groups, GROUP_LEVELS))
fields$group_lab <- factor(fields$group_lab, levels = group_order)

sample_order <- fields %>%
  distinct(group_lab, sample_lab, Animal, Slide, run_id) %>%
  arrange(group_lab, suppressWarnings(as.numeric(Animal)), Animal, run_id, Slide)
if (anyDuplicated(sample_order$sample_lab))
  warning("Two different tumours share a sample label; they will be plotted ",
          "as separate bars but are easy to confuse. Give them distinct Sample ",
          "names in sample_key.csv.", call. = FALSE)
fields$sample_lab <- factor(fields$sample_lab,
                            levels = unique(sample_order$sample_lab))

message("\ngroup order: ", paste(levels(fields$group_lab), collapse = "  |  "))
message("tumours per group:")
print(as.data.frame(fields %>% distinct(group_lab, sample_lab) %>%
                      count(group_lab, name = "n_tumours")), row.names = FALSE)


# =============================================================================
# 5. FILTER
# =============================================================================

# Robust upper cutoff on a right-skewed positive variable:
# median + k * MAD on the log1p scale, mapped back to the original units.
robust_upper <- function(x, k) {
  x <- x[is.finite(x) & x >= 0]
  if (length(x) < 10) return(Inf)
  lx <- log1p(x)
  s  <- stats::mad(lx, constant = 1.4826)
  if (!is.finite(s) || s <= 0) return(Inf)
  expm1(stats::median(lx) + k * s)
}

# Robust cutoff on one metric: median +/- k * MAD, on the log1p scale for
# right-skewed quantities and on the raw scale otherwise. Returns Inf (upper
# tail) or -Inf (lower tail) when there is too little data, or no spread, for a
# cutoff to mean anything - which switches that test off rather than inventing
# a boundary from three fields.
robust_cut <- function(x, k, side = "upper", min_n = 20, log_scale = TRUE) {
  none <- if (side == "upper") Inf else -Inf
  x <- x[is.finite(x)]
  if (is.na(k) || !is.finite(k) || k <= 0 || length(x) < min_n) return(none)
  lx <- if (log_scale) log1p(pmax(x, 0)) else x
  s  <- stats::mad(lx, constant = 1.4826)
  if (!is.finite(s) || s <= 0) return(none)
  m <- stats::median(lx)
  z <- if (side == "upper") m + k * s else m - k * s
  if (log_scale) expm1(z) else z
}

scope_cols <- switch(DAB_UPPER_SCOPE,
                     "global" = character(0),
                     "run"    = "run_id",
                     "sample" = "sample_id",
                     stop("DAB_UPPER_SCOPE must be 'global', 'run' or 'sample'.",
                          call. = FALSE))

if (length(scope_cols)) {
  fields <- fields %>%
    group_by(across(all_of(scope_cols))) %>%
    mutate(dab_upper_cut = pmin(robust_upper(dab_density, DAB_UPPER_K),
                                DAB_ABS_MAX)) %>%
    ungroup()
} else {
  fields <- fields %>%
    mutate(dab_upper_cut = pmin(robust_upper(dab_density, DAB_UPPER_K),
                                DAB_ABS_MAX))
}

# exposure deviation from the median background of its own run
fields <- fields %>%
  group_by(run_id) %>%
  mutate(bg_dev = pmax(abs(BG_R - stats::median(BG_R, na.rm = TRUE)),
                       abs(BG_G - stats::median(BG_G, na.rm = TRUE)),
                       abs(BG_B - stats::median(BG_B, na.rm = TRUE)))) %>%
  ungroup()

# The macro only fills BG_* when its white balance step is on. Without them the
# exposure filter would drop every field, so it is disabled with a warning.
if (!is.na(EXPOSURE_TOL) && all(is.na(fields$bg_dev))) {
  warning("EXPOSURE_TOL is set but BG_R/BG_G/BG_B are empty, so the exposure ",
          "filter has been disabled. Re-run the macro with background ",
          "normalisation enabled if you want it.", call. = FALSE)
  EXPOSURE_TOL <- NA_real_
}

# --- FILTER 6: non-specific DAB, per field ----------------------------------
# side  = which tail is the bad one. The two transmittances are "lower"
#         because darker means more brown.
# log_scale = log1p before taking median and MAD. Right for a percentage of
#         area, which piles up near zero and has a long tail; wrong for a
#         transmittance, which is bounded and roughly symmetric.
destain_spec <- tibble::tibble(
  metric    = c("dab_area_frac", "dab_reject_pct", "dab_tint_pct",
                "dab_haze_med", "dab_bg_gray"),
  side      = c("upper", "upper", "upper", "lower", "lower"),
  log_scale = c(TRUE, TRUE, TRUE, FALSE, FALSE),
  abs_cut   = c(DAB_AREA_MAX_PCT, DAB_REJECT_MAX_PCT, DAB_TINT_MAX_PCT,
                DAB_HAZE_MED_MIN, DAB_BG_GRAY_MIN),
  label     = c("DAB area, % of tissue",
                "DAB area rejected by size/shape, %",
                "tinted tissue, % of tissue",
                "median DAB transmittance in tissue",
                "mean DAB transmittance off the objects")
)
destain_spec <- destain_spec %>% filter(metric %in% DESTAIN_METRICS)

have_metric <- vapply(destain_spec$metric, function(m)
  m %in% names(fields) && any(is.finite(fields[[m]])), logical(1))
if (DESTAIN_FILTER && any(!have_metric)) {
  message("\ndestain filter: nothing measured for ",
          paste(destain_spec$metric[!have_metric], collapse = ", "),
          ".\n  These CSVs predate the macro's destain QC block, so those tests ",
          "are off.\n  Re-run the macro to get them.")
}
destain_spec <- destain_spec[have_metric, , drop = FALSE]

destain_scope_cols <- switch(DESTAIN_SCOPE,
                             "global" = character(0),
                             "run"    = "run_id",
                             "sample" = "sample_id",
                             stop("DESTAIN_SCOPE must be 'global', 'run' or ",
                                  "'sample'.", call. = FALSE))
destain_grp <- if (length(destain_scope_cols)) {
  as.character(interaction(fields[destain_scope_cols], drop = TRUE))
} else {
  rep("all", nrow(fields))
}

destain_bad_cols <- character(0)
if (DESTAIN_FILTER && nrow(destain_spec)) {
  for (i in seq_len(nrow(destain_spec))) {
    m    <- destain_spec$metric[i]
    side <- destain_spec$side[i]
    v    <- fields[[m]]
    cut  <- rep(if (side == "upper") Inf else -Inf, length(v))
    for (g in unique(destain_grp)) {
      idx <- which(destain_grp == g)
      cut[idx] <- robust_cut(v[idx], DESTAIN_K, side, DESTAIN_MIN_N,
                             destain_spec$log_scale[i])
    }
    a <- destain_spec$abs_cut[i]
    if (!is.na(a)) cut <- if (side == "upper") pmin(cut, a) else pmax(cut, a)
    bad <- if (side == "upper") v > cut else v < cut
    bad[!is.finite(v)] <- FALSE      # not measured is not the same as bad
    fields[[paste0("destain_cut_", m)]] <- cut
    fields[[paste0("destain_bad_", m)]] <- bad
    destain_bad_cols <- c(destain_bad_cols, paste0("destain_bad_", m))
  }
}

fields$destain_hits <- 0L
fields$destain_why  <- "none"
if (length(destain_bad_cols)) {
  fields$destain_hits <- Reduce(`+`, lapply(destain_bad_cols,
                                            function(cn) as.integer(fields[[cn]])))
  why <- rep("", nrow(fields))
  for (m in destain_spec$metric) {
    b <- fields[[paste0("destain_bad_", m)]]
    why <- ifelse(b, ifelse(why == "", m, paste(why, m, sep = "+")), why)
  }
  fields$destain_why <- ifelse(why == "", "none", why)
}
if (DESTAIN_USE_MACRO_FLAG && any(fields$macro_destain_flag)) {
  mf <- fields$macro_destain_flag
  fields$destain_hits <- fields$destain_hits + as.integer(mf)
  fields$destain_why  <- ifelse(mf,
    ifelse(fields$destain_why == "none", "macro_flag",
           paste(fields$destain_why, "macro_flag", sep = "+")),
    fields$destain_why)
  message("\nmacro's own destain flag is set on ", sum(mf), " field(s).")
}

ok <- function(x) ifelse(is.na(x), FALSE, x)      # NA never passes a filter

fields <- fields %>%
  mutate(
    ok_values   = ok(is.finite(Tissue_pct_field) & is.finite(dab_density)),
    ok_tissue   = ok(Tissue_pct_field >= MIN_TISSUE_PCT_FIELD),
    ok_cells    = ok(H_pct_tissue >= MIN_H_PCT_TISSUE & H_count >= MIN_H_COUNT),
    ok_focus    = if (is.na(FOCUS_MIN)) TRUE else ok(Focus_sobel_mean >= FOCUS_MIN),
    ok_exposure = if (is.na(EXPOSURE_TOL)) TRUE else ok(bg_dev <= EXPOSURE_TOL),
    ok_destain  = if (!DESTAIN_FILTER) TRUE else destain_hits < DESTAIN_MIN_HITS,
    ok_tcells   = ok(dab_density <= dab_upper_cut)
  )

# --- FILTER 6b: whole tumours that did not destain --------------------------
# Judged only on the fields that are otherwise usable, so that a tumour is not
# condemned by its own blank and off-tissue frames.
fields$destain_eligible <- fields$include_ok & fields$ok_values &
  fields$ok_tissue & fields$ok_cells & fields$ok_focus & fields$ok_exposure

destain_failed_samples <- character(0)
samp_destain <- NULL

if (DESTAIN_FILTER && nrow(destain_spec) && any(fields$destain_eligible)) {
  samp_destain <- fields %>%
    filter(destain_eligible) %>%
    group_by(group_lab, sample_lab) %>%
    summarise(n_usable     = n(),
              n_flagged    = sum(!ok_destain),
              frac_flagged = n_flagged / n_usable,
              across(all_of(destain_spec$metric),
                     ~ stats::median(.x, na.rm = TRUE), .names = "med_{.col}"),
              .groups = "drop")

  samp_destain$fail_frac  <- FALSE
  if (!is.na(SAMPLE_DESTAIN_MAX_FRAC))
    samp_destain$fail_frac <- samp_destain$n_usable >= SAMPLE_DESTAIN_MIN_N &
      samp_destain$frac_flagged >= SAMPLE_DESTAIN_MAX_FRAC

  # the tumour's own median against the other tumours' medians
  level_hits <- rep(0L, nrow(samp_destain))
  level_why  <- rep("", nrow(samp_destain))
  for (i in seq_len(nrow(destain_spec))) {
    m    <- destain_spec$metric[i]
    side <- destain_spec$side[i]
    mv   <- samp_destain[[paste0("med_", m)]]
    cut  <- robust_cut(mv, SAMPLE_DESTAIN_K, side, SAMPLE_DESTAIN_MIN_SAMPLES,
                       destain_spec$log_scale[i])
    bad  <- if (side == "upper") mv > cut else mv < cut
    bad[!is.finite(mv)] <- FALSE
    samp_destain[[paste0("level_bad_", m)]] <- bad
    level_hits <- level_hits + as.integer(bad)
    level_why  <- ifelse(bad, ifelse(level_why == "", m,
                                     paste(level_why, m, sep = "+")), level_why)
  }
  min_level_hits <- min(SAMPLE_DESTAIN_MIN_HITS, nrow(destain_spec))
  samp_destain$level_hits <- level_hits
  samp_destain$fail_level <- level_hits >= min_level_hits & min_level_hits > 0

  samp_destain <- samp_destain %>%
    mutate(destain_failed = fail_frac | fail_level,
           destain_fail_why = case_when(
             fail_frac & fail_level ~ paste0("most fields flagged (",
                                             round(100 * frac_flagged), "%) + ",
                                             "tumour median off (", level_why, ")"),
             fail_frac              ~ paste0("most fields flagged (",
                                             round(100 * frac_flagged), "%)"),
             fail_level             ~ paste0("tumour median off (", level_why, ")"),
             TRUE                   ~ "none"))

  destain_failed_samples <- as.character(
    samp_destain$sample_lab[samp_destain$destain_failed])

  if (length(destain_failed_samples)) {
    message("\n*** ", length(destain_failed_samples),
            " tumour(s) dropped whole for failed destaining: ***")
    print(as.data.frame(samp_destain %>%
            filter(destain_failed) %>%
            select(sample_lab, n_usable, n_flagged, frac_flagged,
                   destain_fail_why)), row.names = FALSE)
    message("Look in ", DESTAIN_QC_DIRNAME, "/FAILED_* before accepting this.")
  }
}

fields$ok_sample_destain <-
  !(as.character(fields$sample_lab) %in% destain_failed_samples)

# --- what is left ------------------------------------------------------------
fields <- fields %>%
  mutate(
    keep = include_ok & ok_values & ok_tissue & ok_cells & ok_focus &
           ok_exposure & ok_sample_destain & ok_destain & ok_tcells,
    # a field can fail several tests; it is attributed to the first one here
    drop_reason = case_when(
      !include_ok        ~ "excluded in sample key",
      !ok_values         ~ "missing values",
      !ok_tissue         ~ "incomplete field (low tissue)",
      !ok_cells          ~ "low cellularity (H)",
      !ok_focus          ~ "out of focus",
      !ok_exposure       ~ "exposure outlier",
      !ok_sample_destain ~ "tumour destain failure",
      !ok_destain        ~ "non-specific DAB (destain)",
      !ok_tcells         ~ "T cells too high",
      TRUE               ~ "kept"
    ),
    drop_reason = factor(drop_reason,
      levels = c("kept", "incomplete field (low tissue)", "low cellularity (H)",
                 "non-specific DAB (destain)", "tumour destain failure",
                 "T cells too high", "out of focus", "exposure outlier",
                 "missing values", "excluded in sample key")),
    status = factor(ifelse(keep, "kept", "dropped"), levels = c("kept", "dropped")),
    destain_status = factor(
      ifelse(!ok_sample_destain, "tumour failed",
             ifelse(!ok_destain, "field flagged", "ok")),
      levels = c("ok", "field flagged", "tumour failed"))
  )

message("\nFields: ", nrow(fields), " total, ", sum(fields$keep), " kept (",
        round(100 * mean(fields$keep), 1), "%)")
print(as.data.frame(count(fields, drop_reason, name = "n_fields")), row.names = FALSE)

kept <- fields %>% filter(keep)

# =============================================================================
# 5b. QC IMAGES FOR THE FIELDS THE DESTAIN FILTER REMOVED
#     Copies whichever QC images the macro saved for those fields into one
#     folder, one subfolder per tumour, so the decision can be checked by eye.
#     Nothing is moved or deleted.
# =============================================================================
destain_qc_dir <- file.path(OUT_DIR, DESTAIN_QC_DIRNAME)

# file-system-safe, matching safeName() in the macro
qc_safe <- function(x) gsub("[^A-Za-z0-9._-]", "_", x)

# The macro names its QC files safeName(folder, field key) + "_RGB.jpg" etc,
# where folder is the tile folder relative to the macro's input folder.
qc_prefix <- function(folder, fkey) {
  folder <- ifelse(is.na(folder), "", folder)
  qc_safe(ifelse(folder == "", fkey, paste0(folder, "_", fkey)))
}

destain_dropped <- fields %>%
  filter(!ok_destain | !ok_sample_destain) %>%
  mutate(sample_failed = !ok_sample_destain) %>%
  arrange(desc(sample_failed), desc(destain_hits), desc(dab_area_frac))

if (nrow(destain_dropped)) {
  destain_dropped$qc_image_copied <- FALSE

  if (COLLECT_DESTAIN_QC) {
    dir.create(destain_qc_dir, showWarnings = FALSE, recursive = TRUE)
    d <- utils::head(destain_dropped, DESTAIN_QC_MAX_IMAGES)
    prefixes <- qc_prefix(d$Folder, d$Field_key)

    # one directory listing per run rather than one per field
    listing <- list()
    for (s in unique(dirname(d$csv_path))) {
      f <- c(list.files(file.path(s, "QC_masks"), full.names = TRUE),
             list.files(file.path(s, "QC_tooMuchDAB"), full.names = TRUE))
      listing[[s]] <- f[!dir.exists(f)]
    }

    found    <- rep(FALSE, nrow(d))
    n_copied <- 0L
    for (i in seq_len(nrow(d))) {
      skey <- dirname(d$csv_path[i])
      pool <- if (skey %in% names(listing)) listing[[skey]] else character(0)
      if (!length(pool) || is.na(prefixes[i])) next
      # the trailing underscore stops field 6 from matching field 60
      hit <- pool[startsWith(basename(pool), paste0(prefixes[i], "_"))]
      if (!length(hit)) next
      sub <- file.path(destain_qc_dir,
                       paste0(ifelse(d$sample_failed[i], "FAILED_", ""),
                              qc_safe(as.character(d$sample_lab[i]))))
      dir.create(sub, showWarnings = FALSE, recursive = TRUE)
      cp <- file.copy(hit, file.path(sub, basename(hit)), overwrite = TRUE)
      found[i] <- any(cp)
      n_copied <- n_copied + sum(cp)
    }
    destain_dropped$qc_image_copied[seq_len(nrow(d))] <- found

    message("\ndestain QC images: ", n_copied, " file(s) for ", sum(found),
            " of ", nrow(destain_dropped), " dropped field(s) -> ",
            destain_qc_dir)
    if (sum(found) < nrow(destain_dropped))
      message("  The rest had no QC image saved. They are listed in ",
              "too_much_DAB_fields.csv;\n  to see them, re-run the macro with ",
              "the flagged-field images switched on.")
  }

  destain_report <- destain_dropped %>%
    select(any_of(c("sample_lab", "group_lab", "run_id", "Slide", "ROI",
                    "Field", "Field_key", "File_R", "drop_reason",
                    "destain_why", "destain_hits", "qc_image_copied",
                    "dab_area_frac", "dab_reject_pct", "dab_haze_med",
                    "dab_bg_gray", "dab_tint_pct", "dab_contrast",
                    "dab_px_per_obj", "dab_density", "dab_per_h_area",
                    "DAB_count", "H_count", "Tissue_pct_field",
                    "DAB_destain_why", "csv_path")))
  dir.create(destain_qc_dir, showWarnings = FALSE, recursive = TRUE)
  readr::write_csv(destain_report,
                   file.path(destain_qc_dir, "too_much_DAB_fields.csv"), na = "")
} else {
  message("\ndestain filter: no field flagged",
          if (!DESTAIN_FILTER) " (DESTAIN_FILTER is FALSE)." else ".")
}

if (!is.null(samp_destain))
  readr::write_csv(samp_destain, file.path(OUT_DIR, "destain_by_tumour.csv"),
                   na = "")

if (!nrow(kept))
  stop("Every field was filtered out. If the destain filter did it, loosen ",
       "DESTAIN_K / the absolute cutoffs, or set DESTAIN_FILTER <- FALSE to ",
       "see the data without it.", call. = FALSE)


# --- outlier detection, applied separately within each tumour ---------------

# Generalized ESD (Rosner). Repeatedly removes the most extreme point and
# compares its studentised deviation R_i against the critical value lambda_i.
# The number of outliers is the LARGEST i for which R_i > lambda_i, not the
# first - that is what lets it find several outliers that would otherwise mask
# each other.
esd_flag <- function(v, alpha, kmax, tail) {
  n <- length(v)
  out <- rep(FALSE, n)
  kmax <- min(kmax, n - 2)
  if (kmax < 1) return(out)
  work <- v
  pos  <- seq_len(n)
  cand <- integer(kmax)
  sig  <- rep(FALSE, kmax)
  for (i in seq_len(kmax)) {
    nn <- length(work)
    if (nn < 3) break
    m <- mean(work)
    s <- stats::sd(work)
    if (!is.finite(s) || s <= 0) break
    d <- if (tail == "upper") work - m else abs(work - m)
    j <- which.max(d)
    p <- if (tail == "upper") 1 - alpha / nn else 1 - alpha / (2 * nn)
    tc  <- stats::qt(p, df = nn - 2)
    lam <- (nn - 1) * tc / sqrt(nn * (nn - 2 + tc^2))
    cand[i] <- pos[j]
    sig[i]  <- (d[j] / s) > lam
    work <- work[-j]
    pos  <- pos[-j]
  }
  last <- if (any(sig)) max(which(sig)) else 0L
  if (last > 0) out[cand[seq_len(last)]] <- TRUE
  out
}

tukey_flag <- function(v, mult, tail) {
  q <- stats::quantile(v, c(0.25, 0.75), na.rm = TRUE, names = FALSE)
  iqr <- q[2] - q[1]
  if (!is.finite(iqr) || iqr <= 0) return(rep(FALSE, length(v)))
  if (tail == "upper") v > q[2] + mult * iqr
  else                 v > q[2] + mult * iqr | v < q[1] - mult * iqr
}

mad_flag <- function(v, k, tail) {
  m <- stats::median(v)
  s <- stats::mad(v, constant = 1.4826)
  if (!is.finite(s) || s <= 0) return(rep(FALSE, length(v)))
  if (tail == "upper") (v - m) / s > k else abs(v - m) / s > k
}

flag_outliers <- function(x) {
  out <- rep(FALSE, length(x))
  if (OUTLIER_METHOD == "none") return(out)
  # A field with no objects at all cannot be a HIGH outlier, and including a
  # spike of such fields inflates the SD enough to hide real artifacts from
  # the test. Tested on simulated data: with 30% zero fields, ESD on all
  # fields found none of 3 planted artifacts, while ESD on the signal-bearing
  # fields found exactly 3, with no false positives on clean data.
  use <- is.finite(x)
  if (OUTLIER_DROP_ZEROS) use <- use & x > 0
  if (sum(use) < OUTLIER_MIN_N) return(out)
  v <- x[use]
  if (OUTLIER_LOG) v <- log1p(v)
  f <- switch(
    OUTLIER_METHOD,
    esd   = esd_flag(v, OUTLIER_ALPHA,
                     max(1, floor(OUTLIER_MAX_FRAC * length(v))), OUTLIER_TAIL),
    tukey = tukey_flag(v, OUTLIER_TUKEY_MULT, OUTLIER_TAIL),
    mad   = mad_flag(v, OUTLIER_MAD_K, OUTLIER_TAIL),
    stop("OUTLIER_METHOD must be 'esd', 'tukey', 'mad' or 'none'.", call. = FALSE)
  )
  f[is.na(f)] <- FALSE
  # cap every method at the same share, so one odd tumour cannot lose a
  # large slice of its fields to a rule that was never meant to trim
  cap <- max(1, floor(OUTLIER_MAX_FRAC * length(v)))
  if (sum(f) > cap) {
    dev <- if (OUTLIER_TAIL == "upper") v - stats::median(v)
           else abs(v - stats::median(v))
    dev[!f] <- -Inf
    f <- rep(FALSE, length(v))
    f[order(dev, decreasing = TRUE)[seq_len(cap)]] <- TRUE
  }
  out[use] <- f
  out
}

kept <- kept %>%
  group_by(sample_lab) %>%
  mutate(is_outlier = flag_outliers(dab_per_h_area)) %>%
  ungroup() %>%
  mutate(outlier_status = factor(ifelse(is_outlier, "outlier", "kept"),
                                 levels = c("kept", "outlier")))

message("\noutlier analysis on dab_per_h_area, method = ", OUTLIER_METHOD,
        " (", OUTLIER_TAIL, " tail", if (OUTLIER_LOG) ", log1p scale" else "", ")")
message("flagged ", sum(kept$is_outlier), " of ",
        sum(is.finite(kept$dab_per_h_area)), " fields (",
        round(100 * sum(kept$is_outlier) /
              max(1, sum(is.finite(kept$dab_per_h_area))), 1), "%)")
if (!nrow(kept))
  stop("Every field was filtered out. Loosen the cutoffs in the config block ",
       "and look at 01_qc_distributions to see where they sit.", call. = FALSE)


# =============================================================================
# 6. SUMMARIES
# =============================================================================
sample_summary <- kept %>%
  group_by(group_lab, sample_lab, Genotype, Treatment, Animal,
           run_id, Slide, ROI) %>%
  summarise(
    n_fields        = n(),
    tissue_area     = sum(tissue_norm, na.rm = TRUE),
    DAB_total       = sum(DAB_count, na.rm = TRUE),
    H_total         = sum(H_count, na.rm = TRUE),
    density_pooled  = DAB_total / tissue_area,
    density_mean    = mean(dab_density, na.rm = TRUE),
    density_median  = stats::median(dab_density, na.rm = TRUE),
    density_sd      = stats::sd(dab_density, na.rm = TRUE),
    H_area_total          = sum(h_area_norm, na.rm = TRUE),
    dab_per_h_area_pooled = DAB_total / H_area_total,
    dab_per_h_area_mean   = mean(dab_per_h_area, na.rm = TRUE),
    dab_per_h_area_median = stats::median(dab_per_h_area, na.rm = TRUE),
    DAB_per_100_H   = 100 * DAB_total / H_total,
    H_density       = H_total / tissue_area,
    .groups = "drop"
  ) %>%
  arrange(group_lab, sample_lab)

attrition <- fields %>%
  count(group_lab, sample_lab, drop_reason, name = "n_fields") %>%
  group_by(sample_lab) %>%
  mutate(pct = 100 * n_fields / sum(n_fields)) %>%
  ungroup()

# --- the haematoxylin-area metric, summarised with and without outliers -----
keptH <- kept %>% filter(is.finite(dab_per_h_area))

ANALYSIS_LEVELS <- c("All fields", "Outliers removed")

summarise_h <- function(d, lab) {
  d %>%
    group_by(group_lab, sample_lab, Genotype, Treatment, Animal,
             run_id, Slide, ROI) %>%
    summarise(
      n_fields     = n(),
      DAB_total    = sum(DAB_count, na.rm = TRUE),
      H_area_total = sum(h_area_norm, na.rm = TRUE),
      value_pooled = DAB_total / H_area_total,
      value_mean   = mean(dab_per_h_area, na.rm = TRUE),
      value_median = stats::median(dab_per_h_area, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(analysis = factor(lab, levels = ANALYSIS_LEVELS))
}

sample_summary_h <- bind_rows(
  summarise_h(keptH,                        ANALYSIS_LEVELS[1]),
  summarise_h(keptH %>% filter(!is_outlier), ANALYSIS_LEVELS[2])
) %>%
  arrange(analysis, group_lab, sample_lab)

# One row per tumour, showing how much the removal actually moved the answer.
outlier_summary <- keptH %>%
  group_by(group_lab, sample_lab, Genotype, Treatment, Animal) %>%
  summarise(
    n_fields        = n(),
    n_outliers      = sum(is_outlier),
    pct_outliers    = 100 * n_outliers / n_fields,
    pooled_all      = sum(DAB_count) / sum(h_area_norm),
    pooled_trimmed  = sum(DAB_count[!is_outlier]) / sum(h_area_norm[!is_outlier]),
    median_all      = stats::median(dab_per_h_area),
    median_trimmed  = stats::median(dab_per_h_area[!is_outlier]),
    max_all         = max(dab_per_h_area),
    max_trimmed     = suppressWarnings(max(dab_per_h_area[!is_outlier])),
    .groups = "drop"
  ) %>%
  mutate(pct_change_pooled = 100 * (pooled_trimmed - pooled_all) / pooled_all) %>%
  arrange(group_lab, sample_lab)

message("\noutliers per tumour (dab_per_h_area):")
print(as.data.frame(outlier_summary %>%
        transmute(group_lab, sample_lab, n_fields, n_outliers,
                  pct_outliers = round(pct_outliers, 1),
                  pooled_all = signif(pooled_all, 4),
                  pooled_trimmed = signif(pooled_trimmed, 4),
                  pct_change = round(pct_change_pooled, 1))),
      row.names = FALSE)

group_summary_h <- sample_summary_h %>%
  group_by(analysis, group_lab) %>%
  summarise(
    n_tumours   = n(),
    mean_pooled = mean(value_pooled, na.rm = TRUE),
    sd_pooled   = stats::sd(value_pooled, na.rm = TRUE),
    sem_pooled  = sd_pooled / sqrt(sum(is.finite(value_pooled))),
    median_pooled = stats::median(value_pooled, na.rm = TRUE),
    .groups = "drop"
  )

group_summary <- sample_summary %>%
  group_by(group_lab) %>%
  summarise(
    n_tumours = n(),
    mean_density_pooled = mean(density_pooled, na.rm = TRUE),
    sd_density_pooled   = stats::sd(density_pooled, na.rm = TRUE),
    sem_density_pooled  = sd_density_pooled / sqrt(sum(is.finite(density_pooled))),
    median_density_pooled = stats::median(density_pooled, na.rm = TRUE),
    .groups = "drop"
  )


# =============================================================================
# 7. PLOTS
# =============================================================================
theme_set(theme_bw(base_size = 11) +
          theme(panel.grid.minor = element_blank(),
                strip.background = element_rect(fill = "grey92", colour = NA),
                legend.position = "top"))

STATUS_COLS <- c(kept = "#2c7fb8", dropped = "#d95f0e")

# Named rather than a Brewer palette: there are now ten drop reasons, more than
# Set2 has colours, and the two destain reasons are worth keeping brown.
REASON_COLS <- c(
  "kept"                          = "#2c7fb8",
  "incomplete field (low tissue)" = "#a6cee3",
  "low cellularity (H)"           = "#b2df8a",
  "non-specific DAB (destain)"    = "#8c510a",
  "tumour destain failure"        = "#d8b365",
  "T cells too high"              = "#fb9a99",
  "out of focus"                  = "#cab2d6",
  "exposure outlier"              = "#fdbf6f",
  "missing values"                = "#bdbdbd",
  "excluded in sample key"        = "#737373")

DESTAIN_COLS <- c("ok"            = "#2c7fb8",
                  "field flagged" = "#8c510a",
                  "tumour failed" = "#d8b365")

plots <- list()

# Prefer the named GROUP_COLOURS, but only if they cover every group actually
# present. Otherwise fall back to Set2, and to hue past its 8-colour limit.
grp_levels <- levels(fields$group_lab)
n_grp <- length(grp_levels)
use_named <- all(grp_levels %in% names(GROUP_COLOURS))

grp_fill <- if (use_named) {
  scale_fill_manual(values = GROUP_COLOURS, guide = "none")
} else if (n_grp <= 8) {
  scale_fill_brewer(palette = "Set2", guide = "none")
} else {
  scale_fill_hue(guide = "none")
}
grp_colour <- if (use_named) {
  scale_colour_manual(values = GROUP_COLOURS, name = NULL)
} else if (n_grp <= 8) {
  scale_colour_brewer(palette = "Set2", name = NULL)
} else {
  scale_colour_hue(name = NULL)
}
grp_colour_off <- if (use_named) {
  scale_colour_manual(values = GROUP_COLOURS, guide = "none")
} else if (n_grp <= 8) {
  scale_colour_brewer(palette = "Set2", guide = "none")
} else {
  scale_colour_hue(guide = "none")
}

add_plot <- function(p, name, w = PLOT_WIDTH, h = PLOT_HEIGHT) {
  plots[[name]] <<- p
  ok_png <- tryCatch({
    ggsave(file.path(OUT_DIR, paste0(name, ".png")), p,
           width = w, height = h, dpi = 150)
    TRUE
  }, error = function(e) FALSE)
  if (!ok_png)
    ggsave(file.path(OUT_DIR, paste0(name, ".pdf")), p, width = w, height = h)
  invisible(p)
}

# ---- 01: QC distributions with the cutoffs drawn on ------------------------
qc_vars <- intersect(c("Tissue_pct_field", "H_pct_tissue", "H_count",
                       "Focus_sobel_mean", "Gray_SD", "dab_density",
                       "dab_per_h_area"),
                     names(fields))

qc_long <- fields %>%
  select(status, all_of(qc_vars)) %>%
  pivot_longer(all_of(qc_vars), names_to = "metric", values_to = "value") %>%
  filter(is.finite(value))

cut_df <- tibble::tibble(
  metric = c("Tissue_pct_field", "H_pct_tissue", "H_count",
             "Focus_sobel_mean", "dab_density"),
  xint   = c(MIN_TISSUE_PCT_FIELD, MIN_H_PCT_TISSUE, MIN_H_COUNT,
             FOCUS_MIN, stats::median(fields$dab_upper_cut, na.rm = TRUE))
) %>% filter(is.finite(xint), metric %in% qc_vars)

p01 <- ggplot(qc_long, aes(x = value, fill = status)) +
  geom_histogram(bins = 60, colour = NA, alpha = 0.85, position = "stack") +
  geom_vline(data = cut_df, aes(xintercept = xint), inherit.aes = FALSE,
             linetype = "dashed", colour = "grey20") +
  facet_wrap(~ metric, scales = "free", ncol = 3) +
  scale_fill_manual(values = STATUS_COLS, name = NULL) +
  labs(title = "Per-field QC metrics, before and after filtering",
       subtitle = paste0("Dashed lines are the cutoffs in the config block. ",
                         "Tune them from these panels."),
       x = NULL, y = "fields")
add_plot(p01, "01_qc_distributions", h = 7)

# ---- 02: what the two main filters are actually separating -----------------
p02 <- ggplot(fields, aes(x = Tissue_pct_field, y = H_pct_tissue,
                          colour = status)) +
  geom_point(size = 0.7, alpha = 0.5) +
  geom_vline(xintercept = MIN_TISSUE_PCT_FIELD, linetype = "dashed",
             colour = "grey20") +
  geom_hline(yintercept = MIN_H_PCT_TISSUE, linetype = "dashed",
             colour = "grey20") +
  scale_colour_manual(values = STATUS_COLS, name = NULL) +
  facet_wrap(~ group_lab) +
  labs(title = "Tissue coverage against cellularity",
       subtitle = "Bottom-left quadrant is blank or off-tissue frames",
       x = "tissue (% of field)", y = "haematoxylin+ (% of tissue)")
add_plot(p02, "02_qc_tissue_vs_cellularity")

# ---- 02b: where the destain cutoffs fall -----------------------------------
# One panel per enabled metric, with the cutoff that was actually used drawn
# on. If a cutoff sits in the middle of one smooth hump, it is cutting a
# continuum rather than separating two populations: raise DESTAIN_K, or set an
# absolute cutoff from the shape you can see here.
if (DESTAIN_FILTER && nrow(destain_spec)) {
  destain_long <- fields %>%
    select(destain_status, all_of(destain_spec$metric)) %>%
    pivot_longer(all_of(destain_spec$metric), names_to = "metric",
                 values_to = "value") %>%
    filter(is.finite(value))

  destain_cut_df <- tibble::tibble(
    metric = destain_spec$metric,
    xint   = unname(vapply(destain_spec$metric, function(m)
      stats::median(fields[[paste0("destain_cut_", m)]], na.rm = TRUE),
      numeric(1)))) %>%
    filter(is.finite(xint))

  p02b <- ggplot(destain_long, aes(x = value, fill = destain_status)) +
    geom_histogram(bins = 60, colour = NA, alpha = 0.9, position = "stack") +
    geom_vline(data = destain_cut_df, aes(xintercept = xint), inherit.aes = FALSE,
               linetype = "dashed", colour = "grey20") +
    facet_wrap(~ metric, scales = "free", ncol = 2) +
    scale_fill_manual(values = DESTAIN_COLS, name = NULL, drop = FALSE) +
    labs(title = "Non-specific DAB: the destain metrics and their cutoffs",
         subtitle = paste0("Dashed line is the median cutoff applied (they ",
                           "vary by scope). Transmittance: 255 = white = no stain."),
         x = NULL, y = "fields")
  add_plot(p02b, "02b_destain_metrics", h = 7)
}

# ---- 02c: how much of each tumour is affected ------------------------------
if (!is.null(samp_destain) && nrow(samp_destain)) {
  p02c <- ggplot(samp_destain, aes(x = sample_lab, y = 100 * frac_flagged,
                                   fill = destain_failed)) +
    geom_col(width = 0.75) +
    geom_hline(yintercept = if (is.na(SAMPLE_DESTAIN_MAX_FRAC)) Inf
               else 100 * SAMPLE_DESTAIN_MAX_FRAC,
               linetype = "dashed", colour = "grey20") +
    facet_grid(~ group_lab, scales = "free_x", space = "free_x") +
    scale_fill_manual(values = c(`FALSE` = "#2c7fb8", `TRUE` = "#8c510a"),
                      name = NULL,
                      labels = c(`FALSE` = "kept", `TRUE` = "dropped whole")) +
    labs(title = "Fields flagged as non-specific DAB, per tumour",
         subtitle = paste0("Of the fields that passed every other filter. ",
                           "Dashed line is SAMPLE_DESTAIN_MAX_FRAC; a tumour ",
                           "over it goes as a unit."),
         x = NULL, y = "% of usable fields flagged") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  add_plot(p02c, "02c_destain_by_tumour")
}

# ---- 03: attrition, per tumour --------------------------------------------
p03 <- ggplot(attrition, aes(x = sample_lab, y = n_fields, fill = drop_reason)) +
  geom_col(width = 0.75) +
  facet_grid(~ group_lab, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = REASON_COLS, name = NULL, drop = FALSE) +
  labs(title = "Fields kept and dropped, per tumour",
       subtitle = "A field failing several tests is attributed to the first one",
       x = NULL, y = "fields") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
add_plot(p03, "03_field_attrition")

# ---- 04: per-field density, per tumour ------------------------------------
y_hi <- stats::quantile(kept$dab_density, Y_CLIP_QUANTILE, na.rm = TRUE)
# if almost every field is zero the quantile collapses to 0 and the axis breaks
if (!is.finite(y_hi) || y_hi <= 0)
  y_hi <- max(c(1, kept$dab_density[is.finite(kept$dab_density)]))

p04 <- ggplot(kept, aes(x = sample_lab, y = dab_density,
                        fill = group_lab)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.55, width = 0.7) +
  geom_jitter(width = 0.18, height = 0, size = 0.5, alpha = 0.25) +
  facet_grid(~ group_lab, scales = "free_x", space = "free_x") +
  coord_cartesian(ylim = c(0, y_hi)) +
  grp_fill +
  labs(title = paste0(MARKER_NAME, "+ cell density per field, kept fields only"),
       subtitle = paste0("y-axis clipped at the ",
                         round(100 * Y_CLIP_QUANTILE, 1),
                         "th percentile; no points were removed"),
       x = NULL, y = DENSITY_LAB) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
add_plot(p04, "04_density_by_tumour")

# ---- 05: group comparison on one value per tumour --------------------------
p05 <- ggplot(sample_summary, aes(x = group_lab, y = density_pooled)) +
  stat_summary(fun = mean, geom = "crossbar", width = 0.45,
               colour = "grey35", fatten = 1.2) +
  stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.18,
               colour = "grey35") +
  geom_point(aes(colour = group_lab), size = 3, alpha = 0.9,
             position = position_jitter(width = 0.08, height = 0)) +
  grp_colour_off +
  labs(title = paste0(MARKER_NAME, "+ density per tumour"),
       subtitle = paste0("One point per tumour (n = ", nrow(sample_summary),
                         "). Bar is the group mean, whiskers are SEM. ",
                         "This is the unit to test on."),
       x = NULL, y = DENSITY_LAB)
add_plot(p05, "05_density_by_group", w = 7)

# ---- 06: does the DAB signal track cellularity? ---------------------------
p06 <- ggplot(kept, aes(x = h_density, y = dab_density)) +
  geom_point(size = 0.6, alpha = 0.35, colour = "#2c7fb8") +
  geom_smooth(method = "loess", formula = y ~ x, se = FALSE,
              colour = "grey20", linewidth = 0.6) +
  facet_wrap(~ group_lab) +
  labs(title = paste0(MARKER_NAME, "+ density against nuclear density"),
       subtitle = paste0("A strong positive trend means density is tracking ",
                         "cellularity; consider DAB_per_100_H instead"),
       x = H_DENSITY_LAB,
       y = DENSITY_LAB)
add_plot(p06, "06_dab_vs_haematoxylin")

# ---- 07: full field-level distribution per group ---------------------------
p07 <- ggplot(kept, aes(x = dab_density, colour = group_lab)) +
  stat_ecdf(linewidth = 0.8) +
  coord_cartesian(xlim = c(0, y_hi)) +
  grp_colour +
  labs(title = paste0("Distribution of per-field ", MARKER_NAME, "+ density"),
       subtitle = "Shows shape differences that group means hide",
       x = DENSITY_LAB,
       y = "cumulative fraction of fields")
add_plot(p07, "07_density_ecdf", w = 8, h = 5.5)

# ---- 08: the 2 x 2 design, one point per tumour ----------------------------
# Only drawn when every tumour has both a genotype and a treatment, i.e. when
# the automatic assignment (or the key) succeeded everywhere.
if (!any(is.na(sample_summary$Genotype)) &&
    !any(is.na(sample_summary$Treatment))) {

  ss2 <- sample_summary %>%
    mutate(
      Genotype  = factor(Genotype,
                         levels = c(intersect(GENOTYPE_LEVELS, Genotype),
                                    setdiff(unique(Genotype), GENOTYPE_LEVELS))),
      Treatment = factor(Treatment,
                         levels = c(intersect(TREATMENT_LEVELS, Treatment),
                                    setdiff(unique(Treatment), TREATMENT_LEVELS)))
    )

  p08 <- ggplot(ss2, aes(x = Genotype, y = density_pooled)) +
    stat_summary(fun = mean, geom = "crossbar", width = 0.45,
                 colour = "grey35", fatten = 1.2) +
    stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.18,
                 colour = "grey35") +
    geom_point(aes(colour = group_lab), size = 3, alpha = 0.9,
               position = position_jitter(width = 0.08, height = 0)) +
    facet_wrap(~ Treatment) +
    grp_colour_off +
    labs(title = "Genotype by treatment",
         subtitle = paste0("One point per tumour. Bar is the group mean, ",
                           "whiskers are SEM."),
         x = NULL, y = DENSITY_LAB)
  add_plot(p08, "08_genotype_by_treatment", w = 7)
} else {
  message("\nPlot 08 (genotype x treatment) skipped: some tumours have no ",
          "genotype or treatment assigned.")
}

# ---- 09: counts per haematoxylin+ area, per field --------------------------
# keptH and the with/without summaries were built in section 6

if (!nrow(keptH)) {
  message("\nPlots 09 and 10 skipped: no kept field has a haematoxylin+ area.")
} else {
  y_hi9 <- stats::quantile(keptH$dab_per_h_area, Y_CLIP_QUANTILE, na.rm = TRUE)
  if (!is.finite(y_hi9) || y_hi9 <= 0)
    y_hi9 <- max(c(1, keptH$dab_per_h_area[is.finite(keptH$dab_per_h_area)]))

  p09 <- ggplot(keptH, aes(x = sample_lab, y = dab_per_h_area,
                           fill = group_lab)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.55, width = 0.7) +
    geom_jitter(width = 0.18, height = 0, size = 0.5, alpha = 0.25) +
    facet_grid(~ group_lab, scales = "free_x", space = "free_x") +
    coord_cartesian(ylim = c(0, y_hi9)) +
    grp_fill +
    labs(title = paste0(MARKER_NAME,
                        "+ objects per haematoxylin+ area, per field"),
         subtitle = paste0("Normalised to stained nuclear area rather than to ",
                           "total tissue area, so acellular\ntissue does not ",
                           "dilute the result. y-axis clipped at the ",
                           round(100 * Y_CLIP_QUANTILE, 1),
                           "th percentile."),
         x = NULL, y = HNORM_LAB) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  add_plot(p09, "09_per_haematoxylin_area_by_tumour")

  # ---- 10: the same metric, one value per tumour ---------------------------
  ssH <- sample_summary %>% filter(is.finite(dab_per_h_area_pooled))

  p10 <- ggplot(ssH, aes(x = group_lab, y = dab_per_h_area_pooled)) +
    stat_summary(fun = mean, geom = "crossbar", width = 0.45,
                 colour = "grey35", fatten = 1.2) +
    stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.18,
                 colour = "grey35") +
    geom_point(aes(colour = group_lab), size = 3, alpha = 0.9,
               position = position_jitter(width = 0.08, height = 0)) +
    grp_colour_off +
    labs(title = paste0(MARKER_NAME, "+ per haematoxylin+ area, per tumour"),
         subtitle = paste0("Pooled within each tumour: total ", MARKER_NAME,
                           "+ count over total haematoxylin+ area (n = ",
                           nrow(ssH), " tumours). Bar is the group mean, ",
                           "whiskers are SEM."),
         x = NULL, y = HNORM_LAB)
  add_plot(p10, "10_per_haematoxylin_area_by_group", w = 7)

  # ---- 11: the same metric on the 2 x 2 design -----------------------------
  if (!any(is.na(ssH$Genotype)) && !any(is.na(ssH$Treatment)) && nrow(ssH)) {
    ssH2 <- ssH %>%
      mutate(
        Genotype  = factor(Genotype,
                           levels = c(intersect(GENOTYPE_LEVELS, Genotype),
                                      setdiff(unique(Genotype), GENOTYPE_LEVELS))),
        Treatment = factor(Treatment,
                           levels = c(intersect(TREATMENT_LEVELS, Treatment),
                                      setdiff(unique(Treatment), TREATMENT_LEVELS)))
      )
    p11 <- ggplot(ssH2, aes(x = Genotype, y = dab_per_h_area_pooled)) +
      stat_summary(fun = mean, geom = "crossbar", width = 0.45,
                   colour = "grey35", fatten = 1.2) +
      stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.18,
                   colour = "grey35") +
      geom_point(aes(colour = group_lab), size = 3, alpha = 0.9,
                 position = position_jitter(width = 0.08, height = 0)) +
      facet_wrap(~ Treatment) +
      grp_colour_off +
      labs(title = paste0("Genotype by treatment, ", MARKER_NAME,
                          "+ per haematoxylin+ area"),
           subtitle = "One point per tumour. Bar is the group mean, whiskers are SEM.",
           x = NULL, y = HNORM_LAB)
    add_plot(p11, "11_per_haematoxylin_area_genotype_by_treatment", w = 7)
  }

  # ======================= OUTLIER ANALYSIS ================================

  # ---- 12: which fields were flagged, per tumour --------------------------
  p12 <- ggplot(keptH, aes(x = sample_lab, y = dab_per_h_area)) +
    geom_boxplot(aes(fill = group_lab), outlier.shape = NA,
                 alpha = 0.45, width = 0.7) +
    geom_jitter(aes(colour = outlier_status), width = 0.18, height = 0,
                size = 0.7, alpha = 0.6) +
    facet_grid(~ group_lab, scales = "free_x", space = "free_x") +
    coord_cartesian(ylim = c(0, y_hi9)) +
    grp_fill +
    scale_colour_manual(values = c(kept = "grey25", outlier = "#d62728"),
                        name = NULL) +
    labs(title = paste0("Fields flagged as outliers within each tumour (",
                        OUTLIER_METHOD, ", ", OUTLIER_TAIL, " tail)"),
         subtitle = paste0("Flagged ", sum(keptH$is_outlier), " of ",
                           nrow(keptH), " fields. The axis is clipped, so the ",
                           "most extreme flagged points\nsit above the panel. ",
                           "Cross-check a few against their QC images before ",
                           "trusting the removal."),
         x = NULL, y = HNORM_LAB) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  add_plot(p12, "12_outliers_flagged_by_tumour")

  # ---- 13: group result, with and without ---------------------------------
  ssh <- sample_summary_h %>% filter(is.finite(value_pooled))

  p13 <- ggplot(ssh, aes(x = group_lab, y = value_pooled)) +
    stat_summary(fun = mean, geom = "crossbar", width = 0.45,
                 colour = "grey35", fatten = 1.2) +
    stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.18,
                 colour = "grey35") +
    geom_point(aes(colour = group_lab), size = 3, alpha = 0.9,
               position = position_jitter(width = 0.08, height = 0)) +
    facet_grid(~ analysis) +
    grp_colour_off +
    labs(title = paste0(MARKER_NAME,
                        "+ per haematoxylin+ area, with and without outliers"),
         subtitle = paste0("One point per tumour, pooled within tumour. ",
                           "If the two panels tell the same story, the result ",
                           "does not\ndepend on the outlier removal."),
         x = NULL, y = HNORM_LAB) +
    theme(axis.text.x = element_text(angle = 20, hjust = 1))
  add_plot(p13, "13_outliers_with_and_without_by_group")

  # ---- 14: how far each individual tumour moved ---------------------------
  p14 <- ggplot(ssh, aes(x = analysis, y = value_pooled, group = sample_lab)) +
    geom_line(aes(colour = group_lab), linewidth = 0.7, alpha = 0.8) +
    geom_point(aes(colour = group_lab), size = 2) +
    facet_grid(~ group_lab) +
    grp_colour_off +
    labs(title = "Effect of outlier removal on each tumour",
         subtitle = paste0("A steep line means that tumour's value rests on a ",
                           "few extreme fields. Flat lines mean\nthe removal ",
                           "changed nothing."),
         x = NULL, y = HNORM_LAB) +
    theme(axis.text.x = element_text(angle = 20, hjust = 1))
  add_plot(p14, "14_outlier_effect_per_tumour")

  # ---- 15: the 2 x 2 design, with and without -----------------------------
  if (!any(is.na(ssh$Genotype)) && !any(is.na(ssh$Treatment))) {
    ssh2 <- ssh %>%
      mutate(
        Genotype  = factor(Genotype,
                           levels = c(intersect(GENOTYPE_LEVELS, Genotype),
                                      setdiff(unique(Genotype), GENOTYPE_LEVELS))),
        Treatment = factor(Treatment,
                           levels = c(intersect(TREATMENT_LEVELS, Treatment),
                                      setdiff(unique(Treatment), TREATMENT_LEVELS)))
      )
    p15 <- ggplot(ssh2, aes(x = Genotype, y = value_pooled)) +
      stat_summary(fun = mean, geom = "crossbar", width = 0.45,
                   colour = "grey35", fatten = 1.2) +
      stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.18,
                   colour = "grey35") +
      geom_point(aes(colour = group_lab), size = 3, alpha = 0.9,
                 position = position_jitter(width = 0.08, height = 0)) +
      facet_grid(analysis ~ Treatment) +
      grp_colour_off +
      labs(title = paste0("Genotype by treatment, with and without outliers"),
           subtitle = "One point per tumour. Bar is the group mean, whiskers are SEM.",
           x = NULL, y = HNORM_LAB)
    add_plot(p15, "15_outliers_with_and_without_2x2", w = 8, h = 8)
  }
}

# ---- combined report -------------------------------------------------------
pdf(file.path(OUT_DIR, "CD3_report.pdf"), width = PLOT_WIDTH,
    height = PLOT_HEIGHT, onefile = TRUE)
for (p in plots) print(p)
invisible(dev.off())


# =============================================================================
# 8. OPTIONAL GROUP TEST  (per tumour, never per field)
# =============================================================================
if (RUN_GROUP_TEST) {
  grp <- sample_summary %>% filter(is.finite(density_pooled))
  n_g <- dplyr::n_distinct(grp$group_lab)
  if (n_g < 2) {
    message("\nGroup test skipped: only one group.")
  } else {
    test_txt <- file.path(OUT_DIR, "group_test.txt")
    con <- file(test_txt, open = "wt")
    writeLines(c("Wilcoxon rank-sum on density_pooled, one value per tumour.",
                 "Fields are pseudoreplicates and are not the unit of analysis.",
                 ""), con)
    writeLines(utils::capture.output(print(as.data.frame(group_summary))), con)
    writeLines("", con)
    if (n_g == 2) {
      res <- stats::wilcox.test(density_pooled ~ factor(group_lab), data = grp)
      writeLines(utils::capture.output(print(res)), con)
    } else {
      res <- stats::pairwise.wilcox.test(grp$density_pooled,
                                         factor(grp$group_lab),
                                         p.adjust.method = "BH")
      writeLines(utils::capture.output(print(res)), con)
    }
    # --- the same test on the haematoxylin-area metric, both ways ----------
    con <- file(test_txt, open = "at")
    writeLines(c("", strrep("-", 70),
                 paste0(MARKER_NAME, "+ per haematoxylin+ area (value_pooled), ",
                        "with and without outlier removal."),
                 paste0("Outlier method: ", OUTLIER_METHOD, ", ", OUTLIER_TAIL,
                        " tail", if (OUTLIER_LOG) ", log1p scale" else ""),
                 "A conclusion that holds in one panel and not the other is a",
                 "conclusion that rests on a handful of fields.", ""), con)
    for (lv in ANALYSIS_LEVELS) {
      d <- sample_summary_h %>%
        filter(analysis == lv, is.finite(value_pooled))
      writeLines(c("", paste0("=== ", lv, " (n = ", nrow(d), " tumours) ===")), con)
      if (dplyr::n_distinct(d$group_lab) < 2) {
        writeLines("  only one group present; test skipped", con)
        next
      }
      res <- if (dplyr::n_distinct(d$group_lab) == 2) {
        stats::wilcox.test(value_pooled ~ factor(group_lab), data = d)
      } else {
        stats::pairwise.wilcox.test(d$value_pooled, factor(d$group_lab),
                                    p.adjust.method = "BH")
      }
      writeLines(utils::capture.output(print(res)), con)
    }
    close(con)
    message("\nGroup test written to: ", test_txt)
  }
}


# =============================================================================
# 9. EXPORTS
# =============================================================================
settings <- tibble::tibble(
  setting = c("INPUT_DIR", "n_csv_files", "RUN_DIR_PREFERENCE",
              "UM_PER_PX_OVERRIDE",
              "um_per_px_used", "density_denominator",
              "MIN_TISSUE_PCT_FIELD", "MIN_H_PCT_TISSUE", "MIN_H_COUNT",
              "FOCUS_MIN", "EXPOSURE_TOL", "DAB_UPPER_K", "DAB_UPPER_SCOPE",
              "DAB_ABS_MAX", "dab_upper_cut_median",
              "DESTAIN_FILTER", "DESTAIN_METRICS_USED", "DESTAIN_K",
              "DESTAIN_SCOPE", "DESTAIN_MIN_HITS", "DESTAIN_USE_MACRO_FLAG",
              "DAB_AREA_MAX_PCT", "DAB_REJECT_MAX_PCT", "DAB_TINT_MAX_PCT",
              "DAB_HAZE_MED_MIN", "DAB_BG_GRAY_MIN",
              "n_fields_destain_flagged", "SAMPLE_DESTAIN_MAX_FRAC",
              "SAMPLE_DESTAIN_K", "tumours_dropped_for_destain",
              "OUTLIER_METHOD", "OUTLIER_TAIL", "OUTLIER_LOG", "OUTLIER_ALPHA",
              "OUTLIER_MAX_FRAC", "OUTLIER_DROP_ZEROS", "n_outlier_fields",
              "n_fields_total", "n_fields_kept", "n_tumours", "run_date"),
  value = c(INPUT_DIR, length(csv_files), RUN_DIR_PREFERENCE,
            UM_PER_PX_OVERRIDE,
            stats::median(fields$um_per_px, na.rm = TRUE), DENSITY_DENOM,
            MIN_TISSUE_PCT_FIELD, MIN_H_PCT_TISSUE, MIN_H_COUNT,
            FOCUS_MIN, EXPOSURE_TOL, DAB_UPPER_K, DAB_UPPER_SCOPE,
            DAB_ABS_MAX, stats::median(fields$dab_upper_cut, na.rm = TRUE),
            DESTAIN_FILTER,
            if (nrow(destain_spec)) paste(destain_spec$metric, collapse = " ")
            else "none",
            DESTAIN_K, DESTAIN_SCOPE, DESTAIN_MIN_HITS, DESTAIN_USE_MACRO_FLAG,
            DAB_AREA_MAX_PCT, DAB_REJECT_MAX_PCT, DAB_TINT_MAX_PCT,
            DAB_HAZE_MED_MIN, DAB_BG_GRAY_MIN,
            sum(!fields$ok_destain), SAMPLE_DESTAIN_MAX_FRAC,
            SAMPLE_DESTAIN_K,
            if (length(destain_failed_samples))
              paste(destain_failed_samples, collapse = " ") else "none",
            OUTLIER_METHOD, OUTLIER_TAIL, OUTLIER_LOG, OUTLIER_ALPHA,
            OUTLIER_MAX_FRAC, OUTLIER_DROP_ZEROS, sum(kept$is_outlier),
            nrow(fields), sum(fields$keep), nrow(sample_summary),
            format(Sys.time(), "%Y-%m-%d %H:%M:%S")) %>% as.character()
)

readr::write_csv(fields,         file.path(OUT_DIR, "fields_all_annotated.csv"), na = "")
readr::write_csv(kept,           file.path(OUT_DIR, "fields_kept.csv"),          na = "")
readr::write_csv(sample_summary, file.path(OUT_DIR, "sample_summary.csv"),       na = "")
readr::write_csv(group_summary,  file.path(OUT_DIR, "group_summary.csv"),        na = "")
readr::write_csv(attrition,      file.path(OUT_DIR, "attrition_by_tumour.csv"),  na = "")
readr::write_csv(sample_summary_h, file.path(OUT_DIR, "sample_summary_perHarea.csv"), na = "")
readr::write_csv(group_summary_h,  file.path(OUT_DIR, "group_summary_perHarea.csv"),  na = "")
readr::write_csv(outlier_summary,  file.path(OUT_DIR, "outlier_summary.csv"),         na = "")
readr::write_csv(settings,       file.path(OUT_DIR, "filter_settings_used.csv"), na = "")

message("\nWritten to ", OUT_DIR, ":")
message("  CD3_report.pdf              all plots, one per page")
message("  01..15_*.png                individual figures, 02b / 02c are the")
message("                              non-specific DAB panels")
message("  fields_all_annotated.csv    every field, with keep flags and reasons")
message("  fields_kept.csv             fields that passed every filter")
message("  sample_summary.csv          one row per tumour")
message("  group_summary.csv           one row per group")
message("  attrition_by_tumour.csv     what was dropped and why")
message("  sample_summary_perHarea.csv per tumour, with AND without outliers")
message("  group_summary_perHarea.csv  per group, with AND without outliers")
message("  outlier_summary.csv         outliers per tumour and how much they moved it")
message("  destain_by_tumour.csv       non-specific DAB, per tumour")
message("  ", DESTAIN_QC_DIRNAME, "/            QC images of the fields dropped for DAB,")
message("                              plus too_much_DAB_fields.csv listing them all")
message("  filter_settings_used.csv    provenance for this run")
message("\nNext: open 01_qc_distributions and 03_field_attrition before trusting ",
        "any of the result plots.")
