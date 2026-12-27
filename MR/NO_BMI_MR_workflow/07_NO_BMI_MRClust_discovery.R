# NO BMI Step 07: exact previous discovery settings, new exposure effects only.
# ----------------------------- USER SETTINGS ---------------------------------
root <- normalizePath(getwd(), mustWork = TRUE)
harmonisation_dir <- file.path(root, "prepared", "full")
TARGET_STRATA   <- c("post", "peri", "pre")
TARGET_OUTCOMES <- c("mixed", "type1")
TARGET_HORMONES <- c("testo", "shbg")
HARMONISATION_ACTION <- 2L
PROBABILITY_CUTOFF <- 0.80
MIN_SUBSTANTIVE_CLUSTER_N <- 4L
BX_ABS_EPSILON <- 1e-8
BASE_SEED <- 20261114L

suppressPackageStartupMessages(library(data.table))
if (!requireNamespace("mrclust", quietly = TRUE)) {
  stop(paste0(
    "The 'mrclust' package is not installed. Install it once with:\n",
    "  install.packages('remotes')\n",
    "  remotes::install_github('cnfoley/mrclust', build_vignettes = FALSE)\n",
    "Then re-run this script."
  ))
}

# Explicit paths; never discover a BMI-adjusted directory by modification time.
ref_dir <- file.path(root, "mrclust_BMI_reference")
seed_reference <- fread(file.path(ref_dir, "seeds.csv"))
old_assign <- fread(file.path(ref_dir, "assignments.csv"), colClasses = c(cluster_class="character"))
if (as.character(packageVersion("mrclust")) != "0.1.0")
  stop("Use the original mrclust 0.1.0 environment for comparable discovery.")
sv_file <- file.path(harmonisation_dir, "SVMR_harmonised_all_actions.csv")
mv_file <- file.path(harmonisation_dir, "MVMR_harmonised_all_actions.csv")
sv <- fread(sv_file, showProgress = FALSE)
mv <- fread(mv_file, showProgress = FALSE)

required_sv <- c("outcome", "stratum", "hormone", "group_id", "action",
                 "SNP", "keep", "exposure_beta", "exposure_se",
                 "outcome_beta_aligned", "outcome_se")
required_mv <- c("outcome", "stratum", "group_id", "action", "SNP", "keep")
if (length(setdiff(required_sv, names(sv)))) {
  stop("Missing SVMR columns: ", paste(setdiff(required_sv, names(sv)), collapse = ", "))
}
if (length(setdiff(required_mv, names(mv)))) {
  stop("Missing MVMR columns: ", paste(setdiff(required_mv, names(mv)), collapse = ", "))
}

is_true <- function(x) !is.na(x) & toupper(as.character(x)) == "TRUE"
sv[, keep := is_true(keep)]
mv[, keep := is_true(keep)]
# Validate that the input is the already completed NO_BMI Step 01, not merely
# a copy of the BMI-adjusted harmonisation with the same SNP IDs.
replacement <- fread(file.path(root, "prepared", "exposure_replacement_audit.csv"))
replacement <- replacement[analysis_set == "full_SVMR" & action == 2L & hormone %in% TARGET_HORMONES & group_id %in% as.vector(outer(paste0("svmr_", TARGET_STRATA), TARGET_HORMONES, paste, sep="_"))]
stopifnot(nrow(replacement) == 806L, !anyDuplicated(replacement[, .(outcome,group_id,SNP)]))
check_input <- sv[action == 2L & keep & stratum %in% TARGET_STRATA & hormone %in% TARGET_HORMONES]
ck <- merge(check_input[,.(outcome,group_id,SNP,exposure_beta,exposure_se)],replacement[,.(outcome,group_id,SNP,new_beta,new_se)],by=c("outcome","group_id","SNP"),all=TRUE)
stopifnot(nrow(ck) == 806L,all(abs(ck$exposure_beta-ck$new_beta)<1e-12),all(abs(ck$exposure_se-ck$new_se)<1e-12))

out_dir <- file.path(root, "results", "mrclust_no_bmi", "discovery")
if (dir.exists(out_dir)) stop("Output directory already exists: ", out_dir)
dir.create(out_dir, recursive = TRUE)
cat("\nMR-Clust input: ", harmonisation_dir, "\nOutput: ", out_dir, "\n", sep = "")

# -------------------------------- FIT MODELS ---------------------------------
allocations <- list()
input_audits <- list()
fit_problems <- list()
raw_fits <- list()
model_index <- 0L # loop counter only; actual seed comes from recorded schedule

for (oc in TARGET_OUTCOMES) {
  for (st in TARGET_STRATA) {
    for (hm in TARGET_HORMONES) {
      model_index <- model_index + 1L
      label <- paste(oc, st, hm, sep = "__")
      gid <- paste0("svmr_", st, "_", hm)
      cat("\nMR-Clust: ", label, "\n", sep = "")

      idx <- which(sv[["outcome"]] == oc & sv[["group_id"]] == gid &
                   sv[["action"]] == HARMONISATION_ACTION)
      d_all <- copy(sv[idx])
      if (!nrow(d_all)) stop("Missing harmonised SVMR group: ", label)
      d_kept <- d_all[which(d_all[["keep"]])]

      valid <- is.finite(d_kept[["exposure_beta"]]) &
               is.finite(d_kept[["exposure_se"]]) &
               is.finite(d_kept[["outcome_beta_aligned"]]) &
               is.finite(d_kept[["outcome_se"]]) &
               d_kept[["exposure_se"]] > 0 & d_kept[["outcome_se"]] > 0 &
               abs(d_kept[["exposure_beta"]]) > BX_ABS_EPSILON
      d <- copy(d_kept[which(valid)])
      setorder(d, SNP)  # reproduce original ordering
      # The exact same action-2 instruments, outcome effects and alleles are required.
      old <- copy(old_assign[ outcome == oc & stratum == st & hormone == hm ])
      setorder(old, SNP)
      stopifnot(nrow(old) > 0L, identical(as.character(d$SNP), as.character(old$SNP)))
      for (nm in c("outcome_beta_aligned", "outcome_se")) {
        stopifnot(all(abs(d[[nm]] - old[[nm]]) < 1e-12))
      }
      for (nm in c("reference_effect_allele", "reference_other_allele")) {
        stopifnot(identical(as.character(d[[nm]]), as.character(old[[nm]])))
      }

      input_audits[[label]] <- data.table(
        outcome = oc, stratum = st, hormone = hm, group_id = gid,
        n_input = nrow(d_all), n_action2_kept = nrow(d_kept),
        n_invalid_or_nearzero_bx = sum(!valid), n_fitted = nrow(d),
        action = HARMONISATION_ACTION
      )

      if (nrow(d) < MIN_SUBSTANTIVE_CLUSTER_N) {
        fit_problems[[label]] <- data.table(
          outcome = oc, stratum = st, hormone = hm,
          issue = "insufficient_eligible_variants",
          detail = paste0("Only ", nrow(d), " variants available"))
        next
      }
      if (anyDuplicated(d[["SNP"]])) stop("Duplicate SNP in MR-Clust input: ", label)

      bx <- as.numeric(d[["exposure_beta"]])
      bxse <- as.numeric(d[["exposure_se"]])
      by <- as.numeric(d[["outcome_beta_aligned"]])
      byse <- as.numeric(d[["outcome_se"]])
      theta <- by / bx
      theta_se <- byse / abs(bx)  # package vignette's first-order SE
      if (any(!is.finite(theta)) || any(!is.finite(theta_se)) ||
          any(theta_se <= 0)) stop("Nonfinite MR-Clust ratio input: ", label)

      # Each fit gets a reproducible seed. Do not select the best seed by p-value.
      original_seed <- seed_reference[model == label & replicate == 0L, seed]
      stopifnot(length(original_seed) == 1L, is.finite(original_seed))
      set.seed(as.integer(original_seed))
      fit_warnings <- character()
      fit <- withCallingHandlers(
        tryCatch(
          mrclust::mr_clust_em(
            theta = theta, theta_se = theta_se,
            bx = bx, by = by, bxse = bxse, byse = byse,
            obs_names = as.character(d[["SNP"]]),
            trait_search = FALSE,
            plot_results = NULL
          ),
          error = function(e) {
            fit_problems[[label]] <<- data.table(
              outcome = oc, stratum = st, hormone = hm,
              issue = "mrclust_fit_error", detail = conditionMessage(e))
            NULL
          }
        ),
        warning = function(w) {
          fit_warnings <<- c(fit_warnings, conditionMessage(w))
          invokeRestart("muffleWarning")
        }
      )
      if (length(fit_warnings)) {
        cat("  Warnings: ", paste(unique(fit_warnings), collapse = " | "), "\n", sep = "")
        fwrite(data.table(warning = unique(fit_warnings)),
               file.path(out_dir, paste0("warnings_", label, ".csv")))
      }
      if (is.null(fit)) next

      if (is.null(fit$results) || is.null(fit$results$best)) {
        stop("MR-Clust result lacks results$best for ", label)
      }
      best <- as.data.table(fit$results$best)
      fields <- c("observation", "cluster_class", "probability", "cluster_mean")
      if (length(setdiff(fields, names(best)))) {
        stop("Unexpected MR-Clust best-result schema for ", label, ": ",
             paste(setdiff(fields, names(best)), collapse = ", "))
      }
      best[, SNP := as.character(observation)]
      if (anyDuplicated(best[["SNP"]]) ||
          !setequal(best[["SNP"]], d[["SNP"]])) {
        stop("MR-Clust assignments do not map 1:1 to input SNPs for ", label)
      }

      best[, cluster_class := as.character(cluster_class)]
      best[, probability := as.numeric(probability)]
      best[, cluster_mean := as.numeric(cluster_mean)]
      if (any(!is.finite(best[["probability"]])) ||
          any(best[["probability"]] < 0 | best[["probability"]] > 1)) {
        stop("Invalid posterior allocation probabilities for ", label)
      }

      # Merge SNP-level input data and cluster results, retaining allele audit.
      sel_cols <- c("SNP", "chr", "pos", "reference_effect_allele",
                    "reference_other_allele", "palindromic", "rsid_discordant",
                    "exposure_beta", "exposure_se", "outcome_beta_aligned",
                    "outcome_se")
      sel_cols <- intersect(sel_cols, names(d))
      z <- merge(
        d[, ..sel_cols],
        best[, .(SNP, cluster_class, probability, cluster_mean)],
        by = "SNP", all.x = TRUE, sort = FALSE
      )
      z[, `:=`(outcome = oc, stratum = st, hormone = hm,
               group_id = gid, action = HARMONISATION_ACTION)]
      z[, ratio_estimate := outcome_beta_aligned / exposure_beta]
      z[, ratio_se_first_order := outcome_se / abs(exposure_beta)]
      z[, is_substantive := !tolower(cluster_class) %in% c("null", "junk")]
      z[, high_prob := probability >= PROBABILITY_CUTOFF]
      cluster_sizes <- z[, .(n_highprob = sum(high_prob)), by = .(cluster_class)]
      z <- merge(z, cluster_sizes, by = "cluster_class", all.x = TRUE, sort = FALSE)
      z[, eligible_cluster_member := is_substantive & high_prob &
          n_highprob >= MIN_SUBSTANTIVE_CLUSTER_N]
      allocations[[label]] <- z
      raw_fits[[label]] <- fit
      cat("  SNPs: ", nrow(z),
          "; candidate high-confidence cluster SNPs: ",
          sum(z[["eligible_cluster_member"]]), "\n", sep = "")
    }
  }
}

input_audit <- rbindlist(input_audits, fill = TRUE)
assignments <- rbindlist(allocations, fill = TRUE)
errors <- rbindlist(fit_problems, fill = TRUE)
if (!nrow(errors)) {
  errors <- data.table(outcome = character(), stratum = character(),
                       hormone = character(), issue = character(), detail = character())
}
if (!nrow(assignments)) {
  fwrite(input_audit, file.path(out_dir, "mrclust_input_audit.csv"))
  fwrite(errors, file.path(out_dir, "mrclust_fit_errors.csv"))
  stop("No MR-Clust models completed; review fit error file")
}

cluster_summary <- assignments[, .(
  n_assigned = .N,
  n_posterior_ge_080 = sum(high_prob),
  n_eligible_for_followup = sum(eligible_cluster_member),
  cluster_mean = unique(cluster_mean)[1],
  average_posterior = mean(probability),
  is_substantive = unique(is_substantive)[1]
), by = .(outcome, stratum, hormone, cluster_class)]
setorder(cluster_summary, outcome, stratum, hormone, cluster_class)

# Direct overlap with existing separately clumped MVMR2 instrument sets.
# NOTE: Direct overlap is NOT a complete proxy-/locus-level mapping.
mvmr_overlap_rows <- list()
for (lab in names(allocations)) {
  z <- allocations[[lab]]
  oc <- unique(z[["outcome"]]); st <- unique(z[["stratum"]]); hm <- unique(z[["hormone"]])
  group_mv <- paste0("mvmr2_", st)
  x <- mv[which(mv[["outcome"]] == oc &
                 mv[["group_id"]] == group_mv &
                 mv[["action"]] == HARMONISATION_ACTION & mv[["keep"]])]
  sel <- z[which(z[["eligible_cluster_member"]])]
  if (nrow(sel)) {
    mvmr_overlap_rows[[lab]] <- data.table(
      outcome = oc, stratum = st, hormone = hm,
      svmrs_cluster_SNP = sel[["SNP"]],
      cluster_class = sel[["cluster_class"]],
      posterior = sel[["probability"]],
      in_current_MVMR2_action2 = sel[["SNP"]] %in% x[["SNP"]]
    )
  }
}
overlap <- rbindlist(mvmr_overlap_rows, fill = TRUE)
if (!nrow(overlap)) {
  overlap <- data.table(outcome = character(), stratum = character(),
                        hormone = character(), svmrs_cluster_SNP = character(),
                        cluster_class = character(), posterior = numeric(),
                        in_current_MVMR2_action2 = logical())
}

# ------------------------------ SAVE OUTPUTS ---------------------------------
fwrite(seed_reference, file.path(out_dir, "mrclust_seed_schedule.csv"))
fwrite(input_audit, file.path(out_dir, "mrclust_input_audit.csv"))
fwrite(assignments, file.path(out_dir, "mrclust_all_SNP_assignments.csv"))
fwrite(cluster_summary, file.path(out_dir, "mrclust_cluster_summary.csv"))
fwrite(overlap, file.path(out_dir, "mrclust_direct_MVMR2_overlap_NOT_FINAL_SELECTION.csv"))
fwrite(errors, file.path(out_dir, "mrclust_fit_errors.csv"))
fwrite(data.table(
  setting = c("primary_action", "posterior_cutoff", "minimum_cluster_size",
              "seed", "source_harmonisation_dir", "mrclust_version"),
  value = c(as.character(HARMONISATION_ACTION), as.character(PROBABILITY_CUTOFF),
            as.character(MIN_SUBSTANTIVE_CLUSTER_N), as.character(BASE_SEED),
            harmonisation_dir, as.character(packageVersion("mrclust")))
), file.path(out_dir, "mrclust_run_settings.csv"))
fwrite(data.table(filename = c(basename(sv_file), basename(mv_file)),
                  md5 = unname(tools::md5sum(c(sv_file, mv_file)))),
       file.path(out_dir, "mrclust_input_checksums.csv"))
saveRDS(list(fits = raw_fits, assignments = assignments,
             cluster_summary = cluster_summary, input_audit = input_audit,
             overlap = overlap, errors = errors,
             input_harmonisation_dir = harmonisation_dir),
        file.path(out_dir, "mrclust_discovery_bundle.rds"))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "R_sessionInfo.txt"))

cat("\n=== MR-Clust cluster summary ===\n")
print(cluster_summary, nrows = Inf)
cat("\n=== Number of confident substantive-cluster SNPs ===\n")
print(assignments[, .(n_confident_substantive = sum(eligible_cluster_member)),
                  by = .(outcome, stratum, hormone)], nrows = Inf)
cat("\n=== Direct overlap with MVMR2 (not final selected loci) ===\n")
if (nrow(overlap)) {
  print(overlap[, .(n_cluster_snps = .N,
                    n_direct_overlap = sum(in_current_MVMR2_action2)),
                by = .(outcome, stratum, hormone, cluster_class)], nrows = Inf)
} else cat("No qualifying substantive cluster contains four high-confidence SNPs.\n")
cat("\nMR-Clust fit errors: ", nrow(errors), "\n", sep = "")
cat("Saved in: ", out_dir, "\n", sep = "")
cat("STOP HERE: Review assignments before cluster-restricted MR.\n")

if (nrow(errors) || length(raw_fits) != 12L || nrow(assignments) != 806L)
  stop("Incomplete discovery; inspect errors before continuing.")
