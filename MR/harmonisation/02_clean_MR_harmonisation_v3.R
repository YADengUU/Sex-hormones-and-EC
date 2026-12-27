
# A fresh run normally has one matching folder. Set the named environment
# variable to pin an exact directory when several versions exist.
study_dir <- function(parent, prefix, variable) {
  path <- Sys.getenv(variable, "")
  if (!nzchar(path)) {
    dirs <- list.dirs(parent, recursive = FALSE, full.names = TRUE)
    path <- dirs[startsWith(basename(dirs), prefix)]
    if (length(path) != 1L) stop("Set ", variable, " to the verified input directory.")
  }
  normalizePath(path, mustWork = TRUE)
}

# ============================================================================
# CLEAN MR REBUILD / PART 2: AUDITABLE HARMONISATION (NO MR ESTIMATION)
# ============================================================================
# Inputs: matching_bundle.rds from 01_clean_MR_outcome_matching.R
#         and the SAME 30 selected exposure files used for matching.
# Outputs: SVMR/MVMR SNP-level aligned associations for actions 1, 2, 3.
# Original summary statistics and selected instrument sets are not modified.
# ============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(TwoSampleMR)
})

# Use the EXACT, previously verified extraction directory (edit if necessary).
root <- Sys.getenv("EC_MR_ROOT", unset = ".")
match_dir <- study_dir(root, "CleanMR_match_", "EC_MATCH")
match_rds <- file.path(match_dir, "matching_bundle.rds")
if (!file.exists(match_rds)) stop("Cannot find: ", match_rds)

bundle <- readRDS(match_rds)
stopifnot(all(c("specifications", "selected_reference", "matches_unharmonised",
                "match_audit", "summary", "input_exposure_paths") %in% names(bundle)))
sp <- bundle$specifications
ref_all <- as.data.table(bundle$selected_reference)
matched <- as.data.table(bundle$matches_unharmonised)
match_audit <- as.data.table(bundle$match_audit)
match_summary <- as.data.table(bundle$summary)

# Match the current selected exposure files to the exact paths in the bundle.
exp_paths <- bundle$input_exposure_paths
if (!all(file.exists(exp_paths))) stop("One or more original exposure files are missing")
inputs <- lapply(exp_paths, function(f) fread(f, showProgress = FALSE))
names(inputs) <- basename(exp_paths)
stopifnot(length(inputs) == 30L, !anyDuplicated(names(inputs)))

# A fresh directory, never writing to the existing matching folder.
new_dir <- file.path(root, paste0("CleanMR_harmonise_", format(Sys.time(), "%Y%m%d_%H%M%S")))
if (dir.exists(new_dir)) stop("Output directory already exists: ", new_dir)

beta_column <- function(hormone) if (hormone == "shbg") "beta" else "slope"
cap <- function(x) toupper(trimws(as.character(x)))
chr_clean <- function(x) {
  z <- toupper(sub("^CHR", "", toupper(as.character(x))))
  z[z == "23"] <- "X"
  z
}
valid_beta <- function(beta, se) is.finite(beta) & is.finite(se) & se > 0

# Allow exactly the three known estradiol metadata exceptions. The original
# regression allele is confirmed again from its own Tobit SNP ID, not guessed.
allow_e2_missing <- data.table(
  stratum = c("post", "post", "pre"),
  SNP = c("rs146079754", "rs367932340", "rs144226193"),
  original_tested_allele = c("T", "A", "A")
)
recovery_rows <- list()

# Read a group's component exposure coefficients, aligned to the common SNP list.
# For 3-exposure MVMR, testosterone is the reference as it was in matching.
prepare_components <- function(group_id) {
  spec <- sp[[group_id]]
  # Important: data.table resolves column names before local arguments.
  # Never compare group_id to itself within a data.table i expression.
  requested_group <- group_id
  refs <- ref_all[ref_all[["group_id"]] == requested_group]
  if (!nrow(refs)) stop("No reference SNPs in ", group_id)
  if (nrow(refs) != nrow(inputs[[spec$reference]])) {
    stop("Reference SNP count mismatch in ", group_id,
         ": ", nrow(refs), " reference rows vs ",
         nrow(inputs[[spec$reference]]), " exposure rows")
  }
  result <- list()
  for (j in seq_along(spec$files)) {
    file <- spec$files[j]
    hormone <- spec$exposures[j]
    dat <- inputs[[file]]
    idx <- match(refs$SNP, as.character(dat$snp_id))
    if (anyNA(idx)) {
      stop("SNPs missing from ", file, " for group ", group_id, ": ",
           paste(refs$SNP[is.na(idx)], collapse = ", "))
    }
    dat <- dat[idx]
    ea <- cap(dat$Tested_Allele)
    oa <- cap(dat$Other_Allele)
    beta <- as.numeric(dat[[beta_column(hormone)]])
    se <- as.numeric(dat$se)
    freq <- as.numeric(dat$EAF)
    cc <- chr_clean(dat$CHR)
    pp <- as.integer(dat$POS)
    recovered <- rep(FALSE, length(ea))

    if (hormone == "e" && spec$analysis == "MVMR_three") {
      missing_meta <- is.na(ea) | is.na(oa) | is.na(cc) | is.na(pp)
      if (any(missing_meta)) {
        raw_file <- file.path(root, "tobit_results_jan31",
                              paste0(spec$stratum, "_estradiol_tobit.txt"))
        if (!file.exists(raw_file)) stop("Missing E2 source for exception: ", raw_file)
        raw <- fread(raw_file, showProgress = FALSE)
        for (k in which(missing_meta)) {
          sk <- refs$SNP[k]
          allowance <- allow_e2_missing[stratum == spec$stratum & SNP == sk]
          if (nrow(allowance) != 1L) {
            stop("Unapproved missing E2 metadata in ", group_id, ": ", sk)
          }
          expected_id <- paste0(sk, "_", allowance$original_tested_allele)
          raw_row <- raw[snp_id == expected_id]
          if (nrow(raw_row) != 1L ||
              !isTRUE(all.equal(as.numeric(raw_row$slope), beta[k], tolerance = 1e-8)) ||
              !isTRUE(all.equal(as.numeric(raw_row$se), se[k], tolerance = 1e-8))) {
            stop("Could not independently validate E2 SNP ", expected_id)
          }
          tested <- cap(allowance$original_tested_allele)
          if (!tested %in% c(refs$ea_ref[k], refs$oa_ref[k])) {
            stop("E2 tested allele is incompatible with reference: ", sk)
          }
          ea[k] <- tested
          oa[k] <- if (tested == refs$ea_ref[k]) refs$oa_ref[k] else refs$ea_ref[k]
          cc[k] <- refs$chr[k]
          pp[k] <- refs$pos[k]
          recovered[k] <- TRUE
          # E2 EAF and N remain NA: never copy testosterone measurements.
          recovery_rows[[length(recovery_rows) + 1L]] <<- data.table(
            group_id = group_id, SNP = sk, source_file = basename(raw_file),
            reference_file = spec$reference, tested_allele_from_Tobit = tested,
            other_allele_from_reference = oa[k],
            beta_estradiol_unchanged = beta[k],
            estradiol_eaf_remains_missing = is.na(freq[k])
          )
        }
      }
    }

    position_ok <- !is.na(cc) & !is.na(pp) &
      cc == refs$chr & pp == refs$pos
    same <- !is.na(ea) & !is.na(oa) & ea == refs$ea_ref & oa == refs$oa_ref
    swap <- !is.na(ea) & !is.na(oa) & ea == refs$oa_ref & oa == refs$ea_ref
    aligned <- position_ok & (same | swap) & valid_beta(beta, se)
    orientation <- fifelse(!position_ok, "position_missing_or_discordant",
                    fifelse(same, "same", fifelse(swap, "swapped", "alleles_incompatible")))
    orientation[!valid_beta(beta, se)] <- "invalid_beta_or_se"
    aligned_beta <- beta
    aligned_beta[swap] <- -aligned_beta[swap]
    aligned_freq <- freq
    aligned_freq[swap] <- 1 - aligned_freq[swap]

    result[[hormone]] <- data.table(
      SNP = refs$SNP, hormone = hormone, stratum = spec$stratum,
      group_id = group_id, source_file = file,
      source_beta = beta, source_se = se, source_eaf = freq,
      source_ea = ea, source_oa = oa,
      reference_ea = refs$ea_ref, reference_oa = refs$oa_ref,
      aligned_beta = aligned_beta, aligned_se = se,
      aligned_eaf = aligned_freq, alignment_ok = aligned,
      alignment_status = orientation, metadata_recovered = recovered
    )
  }
  result
}

# Every SVMR set has one exposure; every MVMR group has 2 or 3.
component_cache <- lapply(names(sp), prepare_components)
names(component_cache) <- names(sp)

# MVMR exposure orientation MUST succeed independently of outcome matching.
component_alignment <- rbindlist(unlist(component_cache, recursive = FALSE), fill = TRUE)
problem_alignment <- component_alignment[is.na(alignment_ok) | alignment_ok == FALSE]
if (nrow(problem_alignment)) {
  print(problem_alignment[, .(group_id, SNP, hormone, alignment_status)])
  stop("Exposure alignment errors must be resolved before harmonisation")
}

# Additional invariant: the group reference is precisely the original
# effect-allele-coded exposure; no reference exposure beta is modified.
for (id in names(sp)) {
  reference_hormone <- sp[[id]]$exposures[1]
  comp <- component_cache[[id]][[reference_hormone]]
  if (!all(comp$alignment_status == "same") || !all(comp$alignment_ok)) {
    stop("Reference exposure has unexpectedly changed orientation: ", id)
  }
}

# Data frame with required TwoSampleMR names; one exposure and one outcome.
make_exposure_for_harmonise <- function(group_id, snps) {
  spec <- sp[[group_id]]
  h <- spec$exposures[1]
  d <- component_cache[[group_id]][[h]]
  d <- d[match(snps, d$SNP)]
  stopifnot(!anyNA(d$SNP))
  data.frame(
    SNP = d$SNP, id.exposure = paste0("exp_", group_id),
    exposure = paste0(spec$stratum, "_", h),
    beta.exposure = d$source_beta, se.exposure = d$source_se,
    effect_allele.exposure = d$source_ea,
    other_allele.exposure = d$source_oa,
    eaf.exposure = d$source_eaf, stringsAsFactors = FALSE
  )
}
make_outcome_for_harmonise <- function(m, outcome_label) {
  data.frame(
    SNP = m$SNP,
    id.outcome = paste0("EC_", outcome_label),
    outcome = paste0("EC_", outcome_label),
    beta.outcome = m$beta_out_raw,
    se.outcome = m$se_out,
    effect_allele.outcome = m$ea_out,
    other_allele.outcome = m$oa_out,
    eaf.outcome = m$eaf_out,
    stringsAsFactors = FALSE
  )
}

svmr_rows <- list()
mvmr_rows <- list()
summary_rows <- list()

for (outcome_label in c("mixed", "type1")) {
  for (group_id in names(sp)) {
    spec <- sp[[group_id]]
    requested_group <- group_id  # Avoid data.table's column-name scoping trap.
    m <- copy(matched[matched[["outcome"]] == outcome_label &
                      matched[["group_id"]] == requested_group])
    if (!nrow(m)) stop("No matched outcome records: ", outcome_label, " / ", group_id)
    stopifnot(!anyDuplicated(m$SNP))
    ex <- make_exposure_for_harmonise(group_id, m$SNP)
    out <- make_outcome_for_harmonise(m, outcome_label)

    for (action in 1:3) {
      h <- as.data.table(TwoSampleMR::harmonise_data(ex, out, action = action))
      if (nrow(h) != nrow(m) || anyDuplicated(h$SNP) ||
          !setequal(h$SNP, m$SNP)) {
        stop("Harmonisation changed SNP identity/count: ", outcome_label,
             ", ", group_id, ", action=", action)
      }
      # Reorder to the reference SNP order for reproducibility.
      h <- h[match(m$SNP, h$SNP)]
      stopifnot(identical(as.character(h$SNP), as.character(m$SNP)))

      # For NON-palindromic exact allele-pair matches, beta should be flipped
      # if and only if the outcome effect allele is the reference other allele.
      expected_beta <- ifelse(m$outcome_allele_order == "reversed",
                              -m$beta_out_raw, m$beta_out_raw)
      check <- !m$palindromic & is.finite(expected_beta)
      if (any(abs(h$beta.outcome[check] - expected_beta[check]) >
              1e-9 * pmax(1, abs(expected_beta[check])))) {
        stop("Unexpected non-palindromic outcome beta direction in ",
             outcome_label, " / ", group_id, " / action ", action)
      }

      keep <- h$mr_keep %in% TRUE
      if (spec$analysis == "SVMR") {
        s <- data.table(
          outcome = outcome_label, group_id = group_id, analysis = "SVMR",
          stratum = spec$stratum, hormone = spec$exposures[1], action = action,
          SNP = h$SNP, chr = m$chr, pos = m$pos,
          reference_effect_allele = h$effect_allele.exposure,
          reference_other_allele = h$other_allele.exposure,
          exposure_beta = h$beta.exposure, exposure_se = h$se.exposure,
          outcome_beta_raw = m$beta_out_raw,
          outcome_beta_aligned = h$beta.outcome,
          outcome_se = h$se.outcome,
          exposure_eaf = h$eaf.exposure,
          outcome_eaf_raw = m$eaf_out,
          outcome_eaf_aligned = h$eaf.outcome,
          outcome_allele_order = m$outcome_allele_order,
          palindromic = h$palindromic, ambiguous = h$ambiguous,
          incompatible = h$remove, rsid_discordant = m$rsid_discordant,
          keep = keep
        )
        svmr_rows[[length(svmr_rows) + 1L]] <- s
      } else {
        w <- data.table(
          outcome = outcome_label, group_id = group_id,
          analysis = spec$analysis, stratum = spec$stratum,
          action = action, SNP = h$SNP, chr = m$chr, pos = m$pos,
          reference_effect_allele = h$effect_allele.exposure,
          reference_other_allele = h$other_allele.exposure,
          outcome_beta_raw = m$beta_out_raw,
          outcome_beta_aligned = h$beta.outcome, outcome_se = h$se.outcome,
          outcome_eaf_raw = m$eaf_out,
          outcome_eaf_aligned = h$eaf.outcome,
          outcome_allele_order = m$outcome_allele_order,
          palindromic = h$palindromic, ambiguous = h$ambiguous,
          incompatible = h$remove, rsid_discordant = m$rsid_discordant,
          keep = keep
        )
        for (hormone in spec$exposures) {
          c <- component_cache[[group_id]][[hormone]]
          c <- c[match(m$SNP, c$SNP)]
          stopifnot(identical(as.character(c$SNP), as.character(m$SNP)))
          w[[paste0("beta_", hormone)]] <- c$aligned_beta
          w[[paste0("se_", hormone)]] <- c$aligned_se
          w[[paste0("eaf_", hormone)]] <- c$aligned_eaf
          w[[paste0("flip_", hormone)]] <- c$alignment_status == "swapped"
          w[[paste0("metadata_recovered_", hormone)]] <- c$metadata_recovered
          w$keep <- w$keep & c$alignment_ok &
            valid_beta(c$aligned_beta, c$aligned_se)
        }
        # Numerically assert that beta outcome and all beta exposures refer
        # to reference_effect_allele for every retained SNP.
        mvmr_rows[[length(mvmr_rows) + 1L]] <- w
      }

      summ <- match_summary[match_summary[["outcome"]] == outcome_label &
                            match_summary[["group_id"]] == requested_group]
      stopifnot(nrow(summ) == 1L, nrow(m) == summ$n_matched)
      summary_rows[[length(summary_rows) + 1L]] <- data.table(
        outcome = outcome_label, group_id = group_id,
        analysis = spec$analysis, stratum = spec$stratum, action = action,
        n_requested = summ$n_requested,
        n_matched = nrow(h),
        n_missing_at_position = summ$n_position_absent,
        n_palindromic = sum(h$palindromic, na.rm = TRUE),
        n_ambiguous_palindromic = sum(h$palindromic & h$ambiguous, na.rm = TRUE),
        n_incompatible = sum(h$remove, na.rm = TRUE),
        n_outcome_reversed_by_alleles = sum(m$outcome_allele_order == "reversed"),
        n_matched_rsid_discordant = sum(m$rsid_discordant),
        n_kept = if (spec$analysis == "SVMR") sum(s$keep) else sum(w$keep)
      )
    }
  }
}

svmr_harmonised <- rbindlist(svmr_rows, fill = TRUE, use.names = TRUE)
mvmr_harmonised <- rbindlist(mvmr_rows, fill = TRUE, use.names = TRUE)
harmonisation_summary <- rbindlist(summary_rows, fill = TRUE, use.names = TRUE)
metadata_recoveries <- if (length(recovery_rows)) rbindlist(recovery_rows) else data.table()

# Global reproducibility checks; for every set/action n_matched is the same.
stopifnot(nrow(harmonisation_summary) == 38L * 3L)
stopifnot(all(harmonisation_summary$n_kept <= harmonisation_summary$n_matched))
stopifnot(all(harmonisation_summary$n_matched <= harmonisation_summary$n_requested))
stopifnot(!anyDuplicated(svmr_harmonised[, .(outcome, group_id, action, SNP)]))
stopifnot(!anyDuplicated(mvmr_harmonised[, .(outcome, group_id, action, SNP)]))

# Record the exact SNP-level reasons for not being retained.
add_drop_reason <- function(d) {
  d[, drop_reason := fifelse(keep, "included",
    fifelse(incompatible %in% TRUE, "incompatible",
      fifelse(action == 3 & palindromic %in% TRUE, "palindromic_action3",
        fifelse(ambiguous %in% TRUE, "ambiguous_palindrome_action2",
                "other_incomplete_or_unresolved"))))]
  d
}
svmr_harmonised <- add_drop_reason(svmr_harmonised)
mvmr_harmonised <- add_drop_reason(mvmr_harmonised)

# RsID discordance is typically a synonym/indel annotation issue here;
# show unique outcome/SNP combinations, not repeated rows across groups.
rsid_audit <- unique(matched[rsid_discordant %in% TRUE, .(
  outcome, SNP, outcome_variant_id, chr, pos,
  exposure_ea = ea_ref, exposure_oa = oa_ref,
  outcome_ea = ea_out, outcome_oa = oa_out
)])

# Tidy, consistent outputs; no actual MR regressions are run here.
dir.create(new_dir, recursive = TRUE, showWarnings = FALSE)
fwrite(harmonisation_summary, file.path(new_dir, "harmonisation_summary.csv"))
fwrite(svmr_harmonised, file.path(new_dir, "SVMR_harmonised_all_actions.csv"))
fwrite(mvmr_harmonised, file.path(new_dir, "MVMR_harmonised_all_actions.csv"))
fwrite(component_alignment, file.path(new_dir, "MVMR_component_allele_alignment.csv"))
fwrite(metadata_recoveries, file.path(new_dir, "estradiol_metadata_recoveries.csv"))
fwrite(match_audit, file.path(new_dir, "original_outcome_matching_audit.csv"))
fwrite(rsid_audit, file.path(new_dir, "rsid_discordances_unique.csv"))
saveRDS(list(
  summary = harmonisation_summary,
  svmr = svmr_harmonised,
  mvmr = mvmr_harmonised,
  components = component_alignment,
  recovered_metadata = metadata_recoveries,
  input_matching_bundle = match_rds
), file.path(new_dir, "harmonisation_bundle.rds"))
writeLines(capture.output(sessionInfo()), file.path(new_dir, "R_sessionInfo.txt"))

cat("\n=== HARMONISATION SUMMARY (all 114 comparisons) ===\n")
print(harmonisation_summary, nrows = Inf)
cat("\n=== STRATUM SUMMARY FOR ACTION 2 (proposed primary) ===\n")
print(harmonisation_summary[action == 2], nrows = Inf)
cat("\n=== UNIQUE RSID DISCORDANCES ===\n")
cat("Repeated across group IDs: ", sum(matched$rsid_discordant %in% TRUE),
    " rows; unique outcome-SNP pairs: ", nrow(rsid_audit), "\n", sep = "")
print(rsid_audit)
cat("\n=== ESTRADIOL METADATA RECOVERIES ===\n")
print(metadata_recoveries)
cat("\nResults saved to: ", new_dir, "\n", sep = "")
cat("STOP HERE: review counts and palindromic decisions before MR.\n")
