# ============================================================================
# CLEAN MR REBUILD / PART 1: INDEPENDENT, ALLELE-AWARE OUTCOME EXTRACTION
# ============================================================================
# Inputs: the existing selected-instrument exposure files (NOT all 400 SNPs)
#         and the two ORIGINAL, unextracted EC GWAS files.
# Output: a new timestamped folder of matched outcome associations and audits.
# This script deliberately does NOT harmonise alleles, flip betas, discard
# palindromic SNPs, run MR or modify any source files.
#
# Run in a fresh R session: source("01_clean_MR_outcome_matching.R")
# Requirements: data.table; enough RAM to read the original EC GWAS files.
# ============================================================================

library(data.table)

root <- Sys.getenv("EC_MR_ROOT", unset = ".")
exposure_dir <- file.path(root, "exposure_files")
original_outcomes <- c(
  mixed = file.path(root, "overall", "GCST90454186.tsv.gz"),
  type1 = file.path(root, "TypeI-only", "GCST006465_GRCh37.tsv.gz")
)

# Output directory is separate from existing results and exposure_files.
run_dir <- file.path(root, paste0("CleanMR_match_", format(Sys.time(), "%Y%m%d_%H%M%S")))
if (dir.exists(run_dir)) stop("Output directory already exists: ", run_dir)

normalise_chr <- function(x) {
  z <- toupper(trimws(as.character(x)))
  z <- sub("^CHR", "", z)
  z[z == "23"] <- "X"
  z
}

normalise_allele <- function(x) {
  toupper(trimws(as.character(x)))
}

# ---- B. Define all 19 DISTINCT instrument sets, without re-clumping ----
# 12 SVMR sets; 4 three-exposure MVMR sets; 3 two-exposure MVMR sets.
specs <- list()
for (s in c("post", "peri", "pre", "hrt")) {
  for (h in c("e", "testo", "shbg")) {
    key <- paste("svmr", s, h, sep = "_")
    specs[[key]] <- list(
      analysis = "SVMR", stratum = s,
      exposures = h, reference = paste0(s, "_", h, "_svmr.txt"),
      files = paste0(s, "_", h, "_svmr.txt")
    )
  }
  key <- paste0("mvmr3_", s)
  specs[[key]] <- list(
    analysis = "MVMR_three", stratum = s,
    exposures = c("testo", "shbg", "e"),
    reference = paste0(s, "_testo_mvmr.txt"),
    files = paste0(s, "_", c("testo", "shbg", "e"), "_mvmr.txt")
  )
}
for (s in c("post", "peri", "pre")) {
  suffix <- if (s == "pre") "mvmr_compareclust" else "mvmr_final"
  key <- paste0("mvmr2_", s)
  specs[[key]] <- list(
    analysis = "MVMR_two", stratum = s,
    exposures = c("testo", "shbg"),
    reference = paste0(s, "_testo_", suffix, ".txt"),
    files = paste0(s, "_", c("testo", "shbg"), "_", suffix, ".txt")
  )
}
stopifnot(length(specs) == 19L)  # 12 SVMR + 4 three-way + 3 two-way

# Read and validate each of the 30 exposure files only once.
all_exposure_files <- unique(unlist(lapply(specs, `[[`, "files"), use.names = FALSE))
stopifnot(length(all_exposure_files) == 30L)
missing_files <- all_exposure_files[!file.exists(file.path(exposure_dir, all_exposure_files))]
if (length(missing_files)) stop("Missing exposure file(s): ", paste(missing_files, collapse = ", "))
if (!all(file.exists(original_outcomes))) {
  stop("Missing original outcome file(s): ", paste(names(original_outcomes)[!file.exists(original_outcomes)], collapse = ", "))
}
exposures <- setNames(lapply(all_exposure_files, function(f) {
  d <- fread(file.path(exposure_dir, f), showProgress = FALSE)
  beta_col <- if (grepl("_shbg_", f)) "beta" else "slope"
  required <- c("snp_id", "CHR", "POS", "Tested_Allele", "Other_Allele",
                "EAF", "N", beta_col, "se", "p_val")
  miss <- setdiff(required, names(d))
  if (length(miss)) stop(f, ": missing columns ", paste(miss, collapse = ", "))
  if (anyNA(d$snp_id) || anyDuplicated(as.character(d$snp_id))) {
    stop(f, ": missing or duplicated SNP IDs")
  }
  d
}), all_exposure_files)

# All component exposure files of each MVMR group must contain the same SNPs.
for (key in names(specs)) {
  sp <- specs[[key]]
  file_ids <- lapply(sp$files, function(f) as.character(exposures[[f]]$snp_id))
  if (!all(vapply(file_ids, function(ids) setequal(ids, file_ids[[1]]), logical(1)))) {
    stop("The exposure files in ", key, " do not have identical SNP sets")
  }
}

# Produce one reference row per (instrument set, SNP).
# For MVMR, TESTOSTERONE is the complete reference used for outcome extraction.
# The 3 missing E2 metadata records are not overwritten; we will handle them
# separately when harmonising every exposure beta to this reference allele.
reference <- rbindlist(lapply(names(specs), function(key) {
  sp <- specs[[key]]
  d <- exposures[[sp$reference]]
  data.table(
    group_id = key,
    analysis = sp$analysis,
    stratum = sp$stratum,
    reference_file = sp$reference,
    SNP = as.character(d$snp_id),
    chr = normalise_chr(d$CHR),
    pos = as.integer(d$POS),
    ea_ref = normalise_allele(d$Tested_Allele),
    oa_ref = normalise_allele(d$Other_Allele),
    eaf_ref = as.numeric(d$EAF)
  )
}), use.names = TRUE)

# Reject invalid reference records rather than silently matching them.
bad_reference <- reference[
  is.na(chr) | is.na(pos) | pos <= 0L |
  is.na(ea_ref) | is.na(oa_ref) |
  !grepl("^[ACGT]+$", ea_ref) | !grepl("^[ACGT]+$", oa_ref) |
  ea_ref == oa_ref
]
if (nrow(bad_reference)) {
  print(bad_reference)
  stop("Invalid reference metadata; resolve these before outcome extraction")
}

# ---- C. Read each original outcome GWAS ONCE, using only needed columns ----
read_original_ec <- function(path, label) {
  id_col <- if (label == "mixed") "rs_id" else "variant_id"
  keep <- c("chromosome", "base_pair_location", "effect_allele",
            "other_allele", "beta", "standard_error",
            "effect_allele_frequency", "p_value", id_col)
  cat("\nReading original ", label, " GWAS (selected columns)...\n", sep = "")
  d <- fread(path, select = keep, showProgress = TRUE)
  setnames(d,
    old = c("chromosome", "base_pair_location", "effect_allele",
            "other_allele", "beta", "standard_error",
            "effect_allele_frequency", "p_value", id_col),
    new = c("chr", "pos", "ea_out", "oa_out", "beta_out_raw",
            "se_out", "eaf_out", "pval_out", "outcome_variant_id")
  )
  d[, `:=`(
    chr = normalise_chr(chr),
    pos = as.integer(pos),
    ea_out = normalise_allele(ea_out),
    oa_out = normalise_allele(oa_out),
    outcome_variant_id = as.character(outcome_variant_id)
  )]
  d[, outcome_row_id := .I]

  # Restrict the original GWAS to coordinates used by selected instruments.
  # This avoids repeatedly joining the whole GWAS for each instrument set.
  target_positions <- unique(reference[, .(chr, pos)])
  setkey(d, chr, pos)
  subset <- d[target_positions, on = .(chr, pos), nomatch = 0L,
              allow.cartesian = TRUE]
  cat(label, ": ", nrow(subset), " original outcome rows at instrument positions\n", sep = "")
  subset
}

# ---- D. Match by GRCh37 chromosome + position + UNORDERED ALLELE PAIR ----
# No strand-complement guesses, no rsID-only assignments, no beta flips.
# Palindromic SNPs are NOT excluded at this stage.
match_one_group <- function(key, outcome_label, outcome_rows) {
  ref <- copy(reference[group_id == key])
  sp <- specs[[key]]
  candidate <- merge(ref, outcome_rows,
                     by = c("chr", "pos"), all.x = TRUE,
                     allow.cartesian = TRUE, sort = FALSE)

  candidate[, allele_pair_match :=
    !is.na(outcome_row_id) &
    ((ea_ref == ea_out & oa_ref == oa_out) |
     (ea_ref == oa_out & oa_ref == ea_out))]
  candidate[is.na(allele_pair_match), allele_pair_match := FALSE]

  per_snp <- candidate[, .(
    position_hits = sum(!is.na(outcome_row_id)),
    matching_allele_rows = sum(allele_pair_match)
  ), by = .(group_id, analysis, stratum, SNP, chr, pos, ea_ref, oa_ref, eaf_ref)]

  per_snp[, status := fifelse(
    position_hits == 0L, "not_found_at_position",
    fifelse(matching_allele_rows == 0L, "allele_pair_not_found",
            fifelse(matching_allele_rows > 1L,
                    "multiple_matching_outcome_rows", "matched"))
  )]
  per_snp[, outcome := outcome_label]

  usable <- per_snp[status == "matched", SNP]
  matched <- candidate[SNP %in% usable & allele_pair_match == TRUE]

  # Guard against two different instrument IDs being assigned to one outcome
  # association (e.g., rsID aliases at the same position and allele pair).
  shared_outcome_rows <- matched[, .N, by = outcome_row_id][N > 1L, outcome_row_id]
  if (length(shared_outcome_rows)) {
    affected <- matched[outcome_row_id %in% shared_outcome_rows, unique(SNP)]
    per_snp[SNP %in% affected, status := "outcome_row_shared_by_instruments"]
    matched <- matched[!outcome_row_id %in% shared_outcome_rows]
  }

  matched[, outcome := outcome_label]
  matched[, outcome_allele_order := fifelse(
    ea_ref == ea_out & oa_ref == oa_out, "same", "reversed"
  )]
  matched[, palindromic :=
    (ea_ref == "A" & oa_ref == "T") |
    (ea_ref == "T" & oa_ref == "A") |
    (ea_ref == "C" & oa_ref == "G") |
    (ea_ref == "G" & oa_ref == "C")]
  matched[, rsid_discordant :=
    grepl("^rs[0-9]+$", SNP, ignore.case = TRUE) &
    grepl("^rs[0-9]+$", outcome_variant_id, ignore.case = TRUE) &
    toupper(SNP) != toupper(outcome_variant_id)]
  matched[is.na(rsid_discordant), rsid_discordant := FALSE]

  # The outcome allele effect still refers to ea_out. No flipping here.
  matched <- matched[, .(
    outcome, group_id, analysis, stratum, reference_file, SNP,
    chr, pos, ea_ref, oa_ref, eaf_ref,
    outcome_variant_id, ea_out, oa_out,
    beta_out_raw, se_out, eaf_out, pval_out,
    outcome_allele_order, palindromic, rsid_discordant,
    outcome_row_id
  )]
  list(per_snp = per_snp, matched = matched)
}

# ---- E. Execute all 19 groups x both outcomes and save diagnostics ----
result <- list()
for (outcome_label in names(original_outcomes)) {
  outcome_rows <- read_original_ec(original_outcomes[[outcome_label]], outcome_label)
  for (key in names(specs)) {
    result[[paste(outcome_label, key, sep = "__")]] <-
      match_one_group(key, outcome_label, outcome_rows)
  }
  rm(outcome_rows)
  gc(verbose = FALSE)
}

per_snp_audit <- rbindlist(lapply(result, `[[`, "per_snp"), use.names = TRUE)
matched_outcome <- rbindlist(lapply(result, `[[`, "matched"), use.names = TRUE)

match_summary <- per_snp_audit[, .(
  n_requested = .N,
  n_matched = sum(status == "matched"),
  n_position_absent = sum(status == "not_found_at_position"),
  n_allele_not_found = sum(status == "allele_pair_not_found"),
  n_multiple_matching = sum(status == "multiple_matching_outcome_rows"),
  n_shared_outcome_row = sum(status == "outcome_row_shared_by_instruments")
), by = .(outcome, group_id, analysis, stratum)]

setorder(match_summary, outcome, analysis, stratum, group_id)
setorder(per_snp_audit, outcome, group_id, SNP)
setorder(matched_outcome, outcome, group_id, SNP)

# Sanity checks: at most 1 exact association per SNP/group/outcome;
# raw outcome betas are never transformed here.
stopifnot(!anyDuplicated(matched_outcome[, .(outcome, group_id, SNP)]))
stopifnot(sum(match_summary$n_matched) == nrow(matched_outcome))

# Write to a fresh directory only AFTER all validation has succeeded.
dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)
fwrite(reference, file.path(run_dir, "selected_instrument_reference.csv"))
fwrite(per_snp_audit, file.path(run_dir, "outcome_match_audit_per_SNP.csv"))
fwrite(matched_outcome, file.path(run_dir, "outcome_matches_UNHARMONISED.csv"))
fwrite(match_summary, file.path(run_dir, "outcome_match_summary.csv"))
saveRDS(list(
  selected_reference = reference,
  match_audit = per_snp_audit,
  matches_unharmonised = matched_outcome,
  summary = match_summary,
  specifications = specs,
  input_exposure_paths = file.path(exposure_dir, all_exposure_files),
  input_outcome_paths = original_outcomes
), file.path(run_dir, "matching_bundle.rds"))

cat("\n========== OUTCOME MATCH SUMMARY ==========\n")
print(match_summary, nrows = Inf)
cat("\nOutcome rsID discrepancies (alleles + position agree): ",
    sum(matched_outcome$rsid_discordant), "\n", sep = "")
cat("\nRows with multiple allele-specific outcome matches: ",
    sum(per_snp_audit$status == "multiple_matching_outcome_rows"), "\n", sep = "")
cat("\nSaved in: ", run_dir, "\n", sep = "")
cat("\nSTOP HERE: Review matching audit before harmonisation or MR.\n")
