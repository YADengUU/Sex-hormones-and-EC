# =============================================================================
# CLEAN MR STEP 6A — MR-Clust seed stability and replay validation
# =============================================================================
# Uses the Step-5 cluster-discovery output and the same action-2 harmonised
# SVMR file. No SNPs are selected/excluded from primary MR; no MR is refitted.
# Cluster labels are NOT assumed comparable across random seeds.
# All baseline cluster memberships remain frozen during this audit.
# =============================================================================

suppressPackageStartupMessages(library(data.table))
if (!requireNamespace("mrclust", quietly = TRUE)) {
  stop("Install mrclust first (package used successfully in Step 5).")
}

# ---- Settings ---------------------------------------------------------------
root <- normalizePath(getwd(), mustWork = TRUE)
mrclust_dir <- file.path(root, "results", "mrclust_no_bmi", "discovery")
N_NEW_SEEDS <- 10L                   # additional seeds PER model
NEW_SEED_START <- 20270001L
posterior_cutoff <- 0.80
minimum_cluster_n <- 4L

# Preserve the actual seed schedule of each original model, including the
# separate peri and post/pre discovery batches.
seed_reference <- fread(file.path(root, "mrclust_BMI_reference", "seeds.csv"))
seed_reference[, replay := !is.na(replay) & toupper(as.character(replay)) == "TRUE"]
model_order <- unique(seed_reference$model)
stopifnot(length(model_order) == 12L, nrow(seed_reference) == 132L)
if (as.character(packageVersion("mrclust")) != "0.1.0")
  stop("Use the original mrclust 0.1.0 environment.")
step5 <- readRDS(file.path(mrclust_dir, "mrclust_discovery_bundle.rds"))
settings <- fread(file.path(mrclust_dir, "mrclust_run_settings.csv"))
get_setting <- function(key) {
  ix <- which(settings[["setting"]] == key)
  if (length(ix) != 1L) stop("Missing/duplicate Step-5 setting: ", key)
  as.character(settings[["value"]][ix])
}
source_dir <- get_setting("source_harmonisation_dir")
base_seed <- as.integer(get_setting("seed"))
if (!is.finite(base_seed)) stop("Could not read Step-5 base seed")
if (as.numeric(get_setting("posterior_cutoff")) != posterior_cutoff || as.integer(get_setting("minimum_cluster_size")) != minimum_cluster_n) stop("Discovery cutoff differs from seed audit")
if (as.integer(get_setting("primary_action")) != 2L)
  stop("This audit expects Step-5 harmonisation action 2")

sv_file <- file.path(source_dir, "SVMR_harmonised_all_actions.csv")
if (!file.exists(sv_file)) stop("Harmonised SVMR source not found: ", sv_file)

# Verify input has not changed since Step 5.
recorded <- fread(file.path(mrclust_dir, "mrclust_input_checksums.csv"))
md5_ix <- which(recorded[["filename"]] == basename(sv_file))
if (length(md5_ix) != 1L) stop("Missing/duplicate Step-5 input checksum")
sv_saved_md5 <- as.character(recorded[["md5"]][md5_ix])
sv_actual_md5 <- unname(tools::md5sum(sv_file))
if (!identical(as.character(sv_saved_md5), as.character(sv_actual_md5))) {
  stop("SVMR harmonised CSV checksum changed since Step 5; do not compare fits")
}

sv <- fread(sv_file, showProgress = FALSE)
sv[, keep := !is.na(keep) & toupper(as.character(keep)) == "TRUE"]
baseline_assign <- as.data.table(copy(step5$assignments))
if (!"eligible_cluster_member" %in% names(baseline_assign))
  stop("Step-5 bundle lacks eligible_cluster_member")
baseline_assign[, eligible_cluster_member := !is.na(eligible_cluster_member) &
                  toupper(as.character(eligible_cluster_member)) == "TRUE"]
if (!setequal(model_order,
  unique(paste(baseline_assign$outcome, baseline_assign$stratum,
               baseline_assign$hormone, sep = "__")))) {
  stop("Discovery groups differ from the expected 12 models")
}
if (!setequal(model_order, names(step5$fits))) {
  stop("Step-5 fit names differ from model_order; inspect saved Step-5 bundle")
}

out_dir <- file.path(root, "results", "mrclust_no_bmi", "stability")
if (dir.exists(out_dir)) stop("Archive existing stability directory first: ", out_dir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
cat("\nStep-5 directory: ", mrclust_dir, "\nOutput directory: ", out_dir,
    "\n", sep = "")

safe_min_bic <- function(fit) {
  b <- as.numeric(unlist(fit$bic, use.names = FALSE))
  b <- b[is.finite(b)]
  if (length(b)) min(b) else NA_real_
}

# Membership is deliberately defined by posterior >=0.80 for non-Null/Junk.
# Model labels are *not* aligned by name, but by maximal overlap with original.
qualified_members <- function(best) {
  d <- as.data.table(copy(best))
  stopifnot(all(c("observation", "cluster_class", "probability") %in% names(d)))
  d[, `:=`(SNP = as.character(observation),
           cluster_class = as.character(cluster_class),
           probability = as.numeric(probability))]
  d <- d[which(!(tolower(d[["cluster_class"]]) %in% c("null", "junk")) &
                     d[["probability"]] >= posterior_cutoff)]
  split(as.character(d$SNP), as.character(d$cluster_class))
}

jaccard <- function(a, b) {
  u <- union(a, b)
  if (!length(u)) return(NA_real_)
  length(intersect(a, b)) / length(u)
}

fit_rows <- list()
member_rows <- list()
fit_errors <- list()
score_rows <- list()
raw_reruns <- list()

for (m in seq_along(model_order)) {
  label <- model_order[[m]]
  parts <- strsplit(label, "__", fixed = TRUE)[[1]]
  oc <- parts[[1]]; st <- parts[[2]]; hm <- parts[[3]]
  gid <- paste0("svmr_", st, "_", hm)
  v <- copy(sv[which(sv[["outcome"]] == oc & sv[["group_id"]] == gid &
                     sv[["action"]] == 2L & sv[["keep"]])])
  setorder(v, SNP)
  b0 <- copy(baseline_assign[which(baseline_assign[["outcome"]] == oc &
                  baseline_assign[["stratum"]] == st &
                  baseline_assign[["hormone"]] == hm)])
  if (anyDuplicated(v$SNP) || !setequal(v$SNP, b0$SNP))
    stop("Step-5 input SNP mismatch for ", label)
  v <- v[match(b0[order(b0$SNP)]$SNP, v$SNP)]
  setorder(v, SNP)
  if (anyNA(v$SNP)) stop("SNP ordering issue for ", label)
  if (any(!is.finite(as.matrix(v[, .(exposure_beta, exposure_se,
                   outcome_beta_aligned, outcome_se)]))))
    stop("Nonfinite coefficient for ", label)

  bx <- v$exposure_beta
  by <- v$outcome_beta_aligned
  bxse <- v$exposure_se
  byse <- v$outcome_se
  if (any(abs(bx) <= 1e-8 | bxse <= 0 | byse <= 0))
    stop("Invalid input coefficients for ", label)

  baseline_best <- as.data.table(step5$fits[[label]]$results$best)
  if (!setequal(as.character(baseline_best$observation), v$SNP))
    stop("Step-5 baseline fit SNPs disagree for ", label)

  # Include even small high-confidence components (such as the original
  # two-SNP testosterone Cluster 2) for a *stability audit*. Only components
  # with at least four members qualify for later exploratory MR.
  b0_nonnull <- b0[which(!(tolower(b0[["cluster_class"]]) %in%
                           c("null", "junk")) &
                         b0[["probability"]] >= posterior_cutoff)]
  baseline_sets <- split(as.character(b0_nonnull$SNP),
                         as.character(b0_nonnull$cluster_class))
  # Include the original RNG seed as the exact-replay audit, plus new seeds.
  seed_table <- seed_reference[model == label, .(replicate, seed, is_replay = replay)]
  setorder(seed_table, replicate)
  stopifnot(nrow(seed_table) == 11L, identical(as.integer(seed_table$replicate), 0:10), sum(seed_table$is_replay) == 1L)


  for (i in seq_len(nrow(seed_table))) {
    rr <- seed_table[i]
    set.seed(as.integer(rr$seed))
    warnings <- character()
    fit <- tryCatch(
      withCallingHandlers(
        mrclust::mr_clust_em(
          theta = by / bx,
          theta_se = byse / abs(bx),
          bx = bx, by = by, bxse = bxse, byse = byse,
          obs_names = as.character(v$SNP),
          trait_search = FALSE,
          plot_results = NULL
        ),
        warning = function(w) {
          warnings <<- c(warnings, conditionMessage(w))
          invokeRestart("muffleWarning")
        }
      ),
      error = function(e) {
        fit_errors[[length(fit_errors) + 1L]] <<- data.table(
          model = label, replicate = rr$replicate,
          seed = rr$seed, error = conditionMessage(e))
        NULL
      }
    )
    if (is.null(fit)) next
    best <- as.data.table(copy(fit$results$best))
    if (!setequal(as.character(best$observation), v$SNP) ||
        anyDuplicated(as.character(best$observation)))
      stop("Unexpected assigned SNPs in model ", label, ", seed ", rr$seed)
    cl <- qualified_members(best)
    n_qual <- sum(vapply(cl, length, integer(1)) >= minimum_cluster_n)

    fit_rows[[length(fit_rows) + 1L]] <- data.table(
      model = label, outcome = oc, stratum = st, hormone = hm,
      replicate = rr$replicate, seed = rr$seed, replay = rr$is_replay,
      n_SNP = nrow(best), n_nonnull_highprob_clusters = length(cl),
      n_qualifying_clusters = n_qual,
      n_qualifying_SNP = sum(vapply(cl, length, integer(1))[
        vapply(cl, length, integer(1)) >= minimum_cluster_n]),
      min_BIC_candidate = safe_min_bic(fit),
      warnings = paste(unique(warnings), collapse = " | ")
    )

    if (rr$is_replay) {
      x <- merge(best[, .(SNP = as.character(observation),
                           cluster_class_replay = as.character(cluster_class),
                           prob_replay = as.numeric(probability))],
                 b0[, .(SNP, cluster_class_baseline = as.character(cluster_class),
                        prob_baseline = as.numeric(probability))],
                 by = "SNP", all = TRUE)
      # Numeric label equality is valid ONLY for exact replay with identical seed.
      replay_exact <- all(x$cluster_class_replay == x$cluster_class_baseline) &&
        max(abs(x$prob_replay - x$prob_baseline)) < 1e-6
      if (!replay_exact) {
        stop("Original seed replay did not reproduce the original MR-Clust ",
             "allocations for ", label,
             ". Check package version, inputs and RNG settings before proceeding.")
      }
    }

    # Save all runs, not just the best-looking one.
    raw_reruns[[paste(label, rr$replicate, sep = "__")]] <- fit

    for (bc in names(baseline_sets)) {
      original_snps <- baseline_sets[[bc]]
      comparisons <- vapply(cl, function(z) jaccard(original_snps, z), numeric(1))
      if (!length(comparisons)) {
        match_id <- NA_character_; match_snps <- character()
        overlap <- 0L; jac <- 0
      } else {
        best_index <- which.max(comparisons)
        match_id <- names(comparisons)[best_index]
        match_snps <- cl[[match_id]]
        overlap <- length(intersect(original_snps, match_snps))
        jac <- unname(comparisons[best_index])
      }
      score_rows[[length(score_rows) + 1L]] <- data.table(
        model = label, outcome = oc, stratum = st, hormone = hm,
        original_cluster = bc, original_n = length(original_snps),
        original_qualifies = length(original_snps) >= minimum_cluster_n,
        replicate = rr$replicate, seed = rr$seed, replay = rr$is_replay,
        matched_cluster_this_seed = match_id,
        matched_highprob_n = length(match_snps),
        matched_qualifies = length(match_snps) >= minimum_cluster_n,
        n_shared = overlap, jaccard = jac,
        identical_SNP_membership = setequal(original_snps, match_snps)
      )
      for (snp in original_snps) {
        member_rows[[length(member_rows) + 1L]] <- data.table(
          model = label, original_cluster = bc, SNP = snp,
          replicate = rr$replicate, seed = rr$seed, replay = rr$is_replay,
          in_corresponding_highprob_cluster = snp %in% match_snps
        )
      }
    }
  }
  cat("Completed ", label, " (", N_NEW_SEEDS, " new seeds + replay)\n", sep = "")
}

fits <- rbindlist(fit_rows, fill = TRUE)
scores <- rbindlist(score_rows, fill = TRUE)
member_audit <- rbindlist(member_rows, fill = TRUE)
errors <- rbindlist(fit_errors, fill = TRUE)
if (!nrow(errors)) errors <- data.table(model = character(), replicate = integer(),
                                       seed = integer(), error = character())

if (!nrow(scores)) scores <- data.table(model=character(), outcome=character(), stratum=character(), hormone=character(), original_cluster=character(), original_n=integer(), original_qualifies=logical(), replicate=integer(), seed=integer(), replay=logical(), matched_cluster_this_seed=character(), matched_highprob_n=integer(), matched_qualifies=logical(), n_shared=integer(), jaccard=numeric(), identical_SNP_membership=logical())
if (!nrow(member_audit)) member_audit <- data.table(model=character(), original_cluster=character(), SNP=character(), replicate=integer(), seed=integer(), replay=logical(), in_corresponding_highprob_cluster=logical())
new_scores <- scores[which(!scores[["replay"]])]
cluster_stability <- new_scores[, .(
  n_successful_seeds = .N,
  mean_jaccard = mean(jaccard),
  minimum_jaccard = min(jaccard),
  fraction_exact_membership = mean(identical_SNP_membership),
  fraction_matched_cluster_qualifies = mean(matched_qualifies),
  median_shared_snps = median(n_shared)
), by = .(model, outcome, stratum, hormone, original_cluster,
          original_n, original_qualifies)]

new_members <- member_audit[which(!member_audit[["replay"]])]
snp_stability <- new_members[, .(
  n_successful_seeds = .N,
  fraction_in_corresponding_cluster = mean(in_corresponding_highprob_cluster)
), by = .(model, original_cluster, SNP)]

fwrite(fits, file.path(out_dir, "mrclust_seed_fit_summary.csv"))
fwrite(scores, file.path(out_dir, "mrclust_seed_cluster_comparisons.csv"))
fwrite(cluster_stability, file.path(out_dir, "mrclust_seed_stability_summary.csv"))
fwrite(snp_stability, file.path(out_dir, "mrclust_seed_SNP_stability.csv"))
fwrite(errors, file.path(out_dir, "mrclust_seed_fit_errors.csv"))
fwrite(data.table(setting = c("n_new_seeds_per_model", "new_seed_start",
                                "posterior_cutoff", "min_cluster_n",
                                "source_step5_dir", "mrclust_version"),
                 value = as.character(c(N_NEW_SEEDS, NEW_SEED_START,
                                        posterior_cutoff, minimum_cluster_n,
                                        mrclust_dir,
                                        as.character(packageVersion("mrclust"))))),
       file.path(out_dir, "mrclust_stability_settings.csv"))
# Retain the full stochastic-fit objects and BIC vectors for later audit.
saveRDS(list(fits = raw_reruns, scores = scores, snp_stability = snp_stability),
        file.path(out_dir, "mrclust_seed_fits.rds"))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "R_sessionInfo.txt"))

cat("\n===== CLUSTER STABILITY, NEW SEEDS =====\n")
print(cluster_stability, nrows = Inf)
cat("\n===== PER-SNP STABILITY =====\n")
print(snp_stability, nrows = Inf)
cat("\nMR-Clust fit errors: ", nrow(errors), "\n", sep = "")
cat("Saved in: ", out_dir, "\n", sep = "")
cat("STOP HERE: Validate stability before defining cluster-only MR instruments.\n")

if (nrow(errors) || nrow(fits) != 132L) stop("Incomplete seed audit; inspect saved results.")
