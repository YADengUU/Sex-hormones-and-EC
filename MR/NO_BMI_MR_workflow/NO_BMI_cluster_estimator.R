# =============================================================================
# CLEAN MR REBUILD / PART 3: ESTIMATION FROM VALIDATED HARMONISED ASSOCIATIONS
# =============================================================================
# Inputs:  SVMR_harmonised_all_actions.csv, MVMR_harmonised_all_actions.csv,
#          harmonisation_summary.csv, created by 02_clean_MR_harmonisation_v3.R.
# Outputs: SVMR and MVMR estimates for actions 1, 2, 3, sensitivity diagnostics,
#          method-status log, independent IVW cross-checks, and reproducible RDS.
# Does NOT rematch SNPs, recompute clumping, flip coefficients, or alter inputs.
# =============================================================================

# -------------------------------- Configuration ------------------------------
root <- normalizePath(getwd(), mustWork = TRUE)
set.seed(314159265L)

# Set a specific CleanMR_harmonise_... directory here if desired. If NULL,
# auto-select the most recently modified COMPLETE harmonisation directory.
harmonisation_dir <- followup_input
# Caller supplies an explicit stage directory and expected number of models.

# Multivariable sensitivity methods. Median is computationally intensive;
# set TRUE and raise iterations to 10000 for your final sensitivity run.
RUN_MV_EGGER <- TRUE
RUN_MV_LASSO <- TRUE
RUN_MV_MEDIAN <- TRUE
MV_MEDIAN_ITERATIONS <- 10000L

suppressPackageStartupMessages({
  library(data.table)
})
needed <- c("TwoSampleMR", "MendelianRandomization", "MVMR")
missing_pkgs <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs)) stop("Install required R packages: ", paste(missing_pkgs, collapse = ", "))

# -------------------------------- Input loading ------------------------------
if (is.null(harmonisation_dir)) {
  folders <- list.dirs(root, recursive = FALSE, full.names = TRUE)
  folders <- folders[grepl("^CleanMR_harmonise_", basename(folders))]
  expected_files <- c("harmonisation_summary.csv",
                      "SVMR_harmonised_all_actions.csv",
                      "MVMR_harmonised_all_actions.csv")
  folders <- folders[vapply(folders, function(z)
    all(file.exists(file.path(z, expected_files))), logical(1))]
  if (!length(folders)) stop("No complete CleanMR_harmonise_ directory in: ", root)
  harmonisation_dir <- folders[order(file.info(folders)$mtime, decreasing = TRUE)[1]]
}
cat("\nReading harmonisation outputs from:\n", harmonisation_dir, "\n")

read_input <- function(filename) {
  full_path <- file.path(harmonisation_dir, filename)
  if (!file.exists(full_path)) stop("Input not found: ", full_path)
  data.table::fread(full_path, showProgress = FALSE)
}
sv <- read_input("SVMR_harmonised_all_actions.csv")
mv <- read_input("MVMR_harmonised_all_actions.csv")
hsum <- read_input("harmonisation_summary.csv")

# Some fread installations return logical CSV columns as character: handle both.
is_true <- function(z) !is.na(z) & toupper(as.character(z)) == "TRUE"
sv[, keep := is_true(keep)]
mv[, keep := is_true(keep)]

required_sv <- c("outcome", "group_id", "stratum", "hormone", "action", "SNP",
                 "keep", "exposure_beta", "exposure_se", "outcome_beta_aligned", "outcome_se")
required_mv <- c("outcome", "group_id", "analysis", "stratum", "action", "SNP",
                 "keep", "beta_testo", "se_testo", "beta_shbg", "se_shbg",
                 "outcome_beta_aligned", "outcome_se")
for (nm in setdiff(required_sv, names(sv))) stop("SVMR data missing: ", nm)
for (nm in setdiff(required_mv, names(mv))) stop("MVMR data missing: ", nm)
if (!all(c("outcome", "group_id", "action", "n_kept") %in% names(hsum))) {
  stop("Unexpected columns in harmonisation_summary.csv")
}
if (nrow(hsum) != followup_expected) stop("Unexpected number of outcome/group/action combinations")

for (d in list(sv, mv)) {
  if (anyDuplicated(d[, .(outcome, group_id, action, SNP)])) {
    stop("Repeated SNP within an outcome/group/action: investigate matching inputs")
  }
  if (nrow(d) > 0L && !setequal(unique(d$action), 2L)) stop("Expected action 2 only")
  keep_rows <- d[which(d[["keep"]])]
  all_beta_cols <- if ("exposure_beta" %in% names(d)) {
    c("exposure_beta", "exposure_se", "outcome_beta_aligned", "outcome_se")
  } else {
    c("beta_testo", "se_testo", "beta_shbg", "se_shbg", "outcome_beta_aligned", "outcome_se")
  }
  for (nm in all_beta_cols) {
    if (any(!is.finite(as.numeric(keep_rows[[nm]])))) stop("Non-finite retained ", nm)
  }
  if ("exposure_se" %in% names(d)) {
    if (any(keep_rows$exposure_se <= 0 | keep_rows$outcome_se <= 0)) stop("Invalid retained SE")
  } else {
    if (any(keep_rows$se_testo <= 0 | keep_rows$se_shbg <= 0 |
            keep_rows$outcome_se <= 0)) stop("Invalid retained SE")
    idx_e <- grepl("^mvmr3_", keep_rows$group_id)
    if (any(idx_e) && (!all(c("beta_e", "se_e") %in% names(keep_rows)) ||
        any(!is.finite(keep_rows$beta_e[idx_e])) ||
        any(!is.finite(keep_rows$se_e[idx_e])) ||
        any(keep_rows$se_e[idx_e] <= 0))) stop("Invalid retained estradiol MVMR data")
  }
}

observed <- rbindlist(lapply(Filter(function(d) nrow(d)>0L, list(sv, mv)), function(d) {
  d[, .(n_kept_observed = sum(keep)), by = .(outcome, group_id, action)]
}))
count_check <- merge(hsum[, .(outcome, group_id, action, n_kept)], observed,
                     by = c("outcome", "group_id", "action"), all = TRUE)
if (nrow(count_check) != followup_expected ||
    anyNA(count_check$n_kept_observed) ||
    any(count_check$n_kept != count_check$n_kept_observed)) {
  print(count_check[which(is.na(n_kept_observed) | n_kept != n_kept_observed)])
  stop("Retained SNP counts disagree with harmonisation summary")
}

out_dir <- followup_output
if (dir.exists(out_dir)) stop("Output directory already exists: ", out_dir)
dir.create(out_dir, recursive = TRUE)

# Do not let a failed optional sensitivity method abort all remaining methods.
fit_log <- list()
log_failure <- function(family, outcome_name, gid, action, method, message) {
  fit_log[[length(fit_log) + 1L]] <<- data.table(
    analysis = family, outcome = outcome_name, group_id = gid,
    action = as.integer(action), method = method, detail = as.character(message)
  )
}
with_log <- function(expr, family, oc, gid, act, method) {
  tryCatch(expr, error = function(e) {
    log_failure(family, oc, gid, act, method, conditionMessage(e))
    NULL
  })
}

# MVMR functions print large diagnostic tables via cat(); keep outputs in files.
quiet_value <- function(expr) {
  value <- NULL
  invisible(capture.output(value <- expr))
  value
}

make_or <- function(beta, se) {
  data.table(
    ci_low = beta - 1.96 * se,
    ci_high = beta + 1.96 * se,
    OR = exp(beta),
    OR_low = exp(beta - 1.96 * se),
    OR_high = exp(beta + 1.96 * se)
  )
}

# --------------------------------- SVMR --------------------------------------
# TwoSampleMR::mr supports harmonised summary estimates. SNP eligibility has
# already been established in part 2; reconstruct a minimal proper input frame.
svmr_results <- list()
svmr_heterogeneity <- list()
svmr_intercept <- list()
svmr_overview <- list()

sv_keys <- unique(sv[, .(outcome, group_id, stratum, hormone, action)])
setorder(sv_keys, outcome, group_id, action)
for (i in seq_len(nrow(sv_keys))) {
  key <- sv_keys[i]
  ix <- which(sv[["outcome"]] == key$outcome &
              sv[["group_id"]] == key$group_id &
              sv[["action"]] == key$action)
  all_rows <- sv[ix]
  v <- all_rows[which(all_rows[["keep"]])]
  n <- nrow(v)
  svmr_overview[[length(svmr_overview) + 1L]] <- data.table(
    outcome = key$outcome, group_id = key$group_id, stratum = key$stratum,
    hormone = key$hormone, action = key$action,
    n_matched = nrow(all_rows), n_kept = n,
    n_palindromic_kept = sum(is_true(v$palindromic)),
    n_rsid_discordant_kept = sum(is_true(v$rsid_discordant))
  )
  if (!n) {
    log_failure("SVMR", key$outcome, key$group_id, key$action,
                "all", "No retained SNPs")
    next
  }
  dat <- data.frame(
    SNP = as.character(v$SNP),
    id.exposure = paste0("exp_", key$group_id),
    exposure = paste0(key$stratum, "_", key$hormone),
    id.outcome = paste0("EC_", key$outcome),
    outcome = paste0("EC_", key$outcome),
    beta.exposure = v$exposure_beta,
    se.exposure = v$exposure_se,
    beta.outcome = v$outcome_beta_aligned,
    se.outcome = v$outcome_se,
    mr_keep = rep(TRUE, n), stringsAsFactors = FALSE
  )
  methods_to_use <- if (n == 1L) {
    "mr_wald_ratio"
  } else if (n == 2L) {
    "mr_ivw"
  } else if (n == 3L) {
    c("mr_ivw", "mr_weighted_median")
  } else {
    c("mr_ivw", "mr_weighted_median", "mr_egger_regression")
  }

  for (meth in methods_to_use) {
    mr_fit <- with_log(
      suppressMessages(TwoSampleMR::mr(dat, method_list = meth)),
      "SVMR", key$outcome, key$group_id, key$action, meth
    )
    if (is.null(mr_fit)) next
    # Handle both data.frame and list-wrapped result API forms.
    if (is.list(mr_fit) && !is.data.frame(mr_fit) && is.data.frame(mr_fit$mr)) {
      mr_fit <- mr_fit$mr
    }
    if (!is.data.frame(mr_fit) || !nrow(mr_fit) ||
        !all(c("method", "b", "se", "pval") %in% names(mr_fit))) {
      log_failure("SVMR", key$outcome, key$group_id, key$action,
                  meth, "Method returned no usable estimates")
      next
    }
    f <- as.data.table(mr_fit)
    f[, `:=`(analysis = "SVMR", outcome = as.character(key$outcome),
             group_id = as.character(key$group_id),
             stratum = as.character(key$stratum),
             hormone = as.character(key$hormone), action = as.integer(key$action),
             n_instruments = as.integer(n), method_id = meth)]
    ci <- make_or(f$b, f$se)
    for (nm in names(ci)) f[[nm]] <- ci[[nm]]
    svmr_results[[length(svmr_results) + 1L]] <- f
  }

  if (n >= 2L) {
    het_methods <- if (n >= 4L) c("mr_ivw", "mr_egger_regression") else "mr_ivw"
    h <- with_log(suppressMessages(TwoSampleMR::mr_heterogeneity(
      dat, method_list = het_methods)),
      "SVMR", key$outcome, key$group_id, key$action, "heterogeneity")
    if (!is.null(h) && is.data.frame(h) && nrow(h)) {
      hh <- as.data.table(h)
      hh[, `:=`(outcome = key$outcome, group_id = key$group_id,
                stratum = key$stratum, hormone = key$hormone,
                action = as.integer(key$action), n_instruments = n)]
      svmr_heterogeneity[[length(svmr_heterogeneity) + 1L]] <- hh
    }
  }
  if (n >= 4L) {
    z <- with_log(suppressMessages(TwoSampleMR::mr_pleiotropy_test(dat)),
                  "SVMR", key$outcome, key$group_id, key$action, "Egger_intercept")
    if (!is.null(z) && is.data.frame(z) && nrow(z)) {
      zz <- as.data.table(z)
      zz[, `:=`(outcome = key$outcome, group_id = key$group_id,
                stratum = key$stratum, hormone = key$hormone,
                action = as.integer(key$action), n_instruments = n)]
      svmr_intercept[[length(svmr_intercept) + 1L]] <- zz
    }
  }
}

# --------------------------------- MVMR --------------------------------------
# Reference exposure order is testo, shbg, e. This is different from the
# E2, testosterone, SHBG order of the original phenotype-correlation matrices.
exposure_order <- function(gid) {
  if (grepl("^mvmr3_", gid)) c("testo", "shbg", "e") else c("testo", "shbg")
}
full_rho <- list(
  post = matrix(c(1, 0.17565, 0.03904,
                  0.17565, 1, -0.01385,
                  0.03904, -0.01385, 1), nrow = 3, byrow = TRUE),
  peri = matrix(c(1, 0.21041, 0.25806,
                  0.21041, 1, -0.04108,
                  0.25806, -0.04108, 1), nrow = 3, byrow = TRUE),
  pre  = matrix(c(1, 0.23525, 0.19373,
                  0.23525, 1, -0.07444,
                  0.19373, -0.07444, 1), nrow = 3, byrow = TRUE),
  hrt  = matrix(c(1, 0.10159, 0.45593,
                  0.10159, 1, -0.02355,
                  0.45593, -0.02355, 1), nrow = 3, byrow = TRUE)
)
for (s in names(full_rho)) {
  dimnames(full_rho[[s]]) <- list(c("e", "testo", "shbg"), c("e", "testo", "shbg"))
}

# S4 slots differ between Egger and other methods. Never substitute StdError
# for StdError.Est, or accidentally export NA Egger estimates.
get_slot_value <- function(obj, choices) {
  for (nm in choices) {
    if (isS4(obj) && nm %in% methods::slotNames(obj)) {
      return(methods::slot(obj, nm))
    }
    if (is.list(obj) && nm %in% names(obj)) return(obj[[nm]])
  }
  NULL
}

# Enforce correct coefficient extraction; return exactly k valid estimates.
extract_mv_estimates <- function(fit, method_name, key, exposure_names, n) {
  k <- length(exposure_names)
  b <- as.numeric(get_slot_value(fit, "Estimate"))
  se <- as.numeric(get_slot_value(fit, c("StdError.Est", "StdError")))
  p <- as.numeric(get_slot_value(fit, c("Pvalue.Est", "Pvalue")))
  if (length(b) != k || length(se) != k || length(p) != k ||
      any(!is.finite(b)) || any(!is.finite(se)) || any(se <= 0)) {
    stop("Unexpected coefficient/SE/p-value vector lengths or estimates for ", method_name,
         "; k=", k, ", beta=", length(b), ", SE=", length(se), ", p=", length(p))
  }
  z <- data.table(
    analysis = key$analysis, outcome = key$outcome, group_id = key$group_id,
    stratum = key$stratum, action = as.integer(key$action),
    exposure = exposure_names, method = method_name,
    n_instruments = n, beta = b, se = se, pval = p,
    exploratory_small_n = n <= k + 3L
  )
  cbind(z, make_or(z$beta, z$se))
}

mvmr_results <- list()
mvmr_diagnostics <- list()
mvmr_conditional_f <- list()
mvmr_overview <- list()
mvmr_ivw_checks <- list()

mv_keys <- unique(mv[, .(outcome, group_id, analysis, stratum, action)])
setorder(mv_keys, outcome, group_id, action)
for (i in seq_len(nrow(mv_keys))) {
  key <- mv_keys[i]
  ix <- which(mv[["outcome"]] == key$outcome &
              mv[["group_id"]] == key$group_id &
              mv[["action"]] == key$action)
  all_rows <- mv[ix]
  v <- all_rows[which(all_rows[["keep"]])]
  n <- nrow(v)
  expos <- exposure_order(key$group_id)
  k <- length(expos)
  mvmr_overview[[length(mvmr_overview) + 1L]] <- data.table(
    outcome = key$outcome, group_id = key$group_id, analysis = key$analysis,
    stratum = key$stratum, action = as.integer(key$action),
    n_matched = nrow(all_rows), n_kept = n, n_exposures = k,
    n_palindromic_kept = sum(is_true(v$palindromic)),
    n_rsid_discordant_kept = sum(is_true(v$rsid_discordant))
  )
  if (n <= k) {
    log_failure("MVMR", key$outcome, key$group_id, key$action,
                "all", paste("Insufficient instruments:", n, "for", k, "exposures"))
    next
  }
  X <- as.matrix(v[, paste0("beta_", expos), with = FALSE])
  Xse <- as.matrix(v[, paste0("se_", expos), with = FALSE])
  storage.mode(X) <- "double"
  storage.mode(Xse) <- "double"
  colnames(X) <- colnames(Xse) <- expos
  by <- as.numeric(v$outcome_beta_aligned)
  byse <- as.numeric(v$outcome_se)
  if (any(!is.finite(X)) || any(!is.finite(Xse)) || any(Xse <= 0) ||
      any(!is.finite(by)) || any(!is.finite(byse)) || any(byse <= 0)) {
    stop("Non-finite retained MVMR beta or SE in ", key$group_id)
  }
  if (qr(X)$rank < k) {
    log_failure("MVMR", key$outcome, key$group_id, key$action,
                "all", "Exposure coefficient matrix has deficient rank")
    next
  }
  # Strict numerical IVW calculation independent of the R package.
  w <- 1 / byse^2
  b_check <- as.numeric(solve(crossprod(X, sweep(X, 1L, w, `*`)),
                              crossprod(X, w * by)))
  q_check <- sum(w * (by - as.numeric(X %*% b_check))^2)
  q_df <- n - k
  mvmr_diagnostics[[length(mvmr_diagnostics) + 1L]] <- data.table(
    outcome = key$outcome, group_id = key$group_id, analysis = key$analysis,
    stratum = key$stratum, action = as.integer(key$action),
    n_instruments = n, n_exposures = k,
    residual_Q_IVW = q_check, Q_df = q_df,
    Q_pval = stats::pchisq(q_check, df = q_df, lower.tail = FALSE),
    weighted_residual_Q_note = "Standard IVW residual Q, not covariance-adjusted modified Q"
  )
  ivw_input <- MendelianRandomization::mr_mvinput(
    bx = X, bxse = Xse, by = by, byse = byse,
    exposure = expos, outcome = key$outcome, snps = v$SNP,
    effect_allele = v$reference_effect_allele,
    other_allele = v$reference_other_allele
  )
  ivw <- with_log(MendelianRandomization::mr_mvivw(ivw_input, model = "random"),
                  "MVMR", key$outcome, key$group_id, key$action, "MV-IVW_random")
  if (is.null(ivw)) {
    stop("Primary MVMR IVW failed; investigate rather than ignore: ",
         key$outcome, "/", key$group_id, "/action=", key$action)
  }
  ivw_est <- extract_mv_estimates(ivw, "MV-IVW_random", key, expos, n)
  if (any(abs(ivw_est$beta - b_check) > 1e-7 * pmax(1, abs(b_check)))) {
    stop("MVMR IVW beta disagrees with direct weighted regression for ",
         key$outcome, "/", key$group_id, "/action=", key$action)
  }
  mvmr_ivw_checks[[length(mvmr_ivw_checks) + 1L]] <- data.table(
    outcome = key$outcome, group_id = key$group_id, action = as.integer(key$action),
    exposure = expos, beta_independent = b_check,
    beta_package = ivw_est$beta, difference = ivw_est$beta - b_check
  )
  mvmr_results[[length(mvmr_results) + 1L]] <- ivw_est

  ivw_fixed <- with_log(MendelianRandomization::mr_mvivw(ivw_input, model = "fixed"),
                        "MVMR", key$outcome, key$group_id, key$action, "MV-IVW_fixed")
  if (!is.null(ivw_fixed)) {
    mvmr_results[[length(mvmr_results) + 1L]] <-
      with_log(extract_mv_estimates(ivw_fixed, "MV-IVW_fixed", key, expos, n),
               "MVMR", key$outcome, key$group_id, key$action, "MV-IVW_fixed_extract")
  }
  if (RUN_MV_EGGER && n > k + 1L) {
    egger <- with_log(MendelianRandomization::mr_mvegger(ivw_input, orientate = 1),
                      "MVMR", key$outcome, key$group_id, key$action, "MV-Egger")
    if (!is.null(egger)) {
      er <- with_log(extract_mv_estimates(egger, "MV-Egger_oriented_to_testo", key, expos, n),
                     "MVMR", key$outcome, key$group_id, key$action, "MV-Egger_extract")
      if (!is.null(er)) mvmr_results[[length(mvmr_results) + 1L]] <- er
      int <- get_slot_value(egger, "Intercept")
      int_se <- get_slot_value(egger, "StdError.Int")
      int_p <- get_slot_value(egger, "Pvalue.Int")
      if (length(int) == 1L && length(int_se) == 1L && length(int_p) == 1L) {
        mvmr_diagnostics[[length(mvmr_diagnostics) + 1L]] <- data.table(
          outcome = key$outcome, group_id = key$group_id, analysis = key$analysis,
          stratum = key$stratum, action = as.integer(key$action),
          n_instruments = n, n_exposures = k,
          MV_Egger_intercept = as.numeric(int),
          MV_Egger_intercept_se = as.numeric(int_se),
          MV_Egger_intercept_pval = as.numeric(int_p)
        )
      }
    }
  }
  if (RUN_MV_LASSO && n > k + 2L) {
    lasso <- with_log(MendelianRandomization::mr_mvlasso(ivw_input, orientate = 1),
                      "MVMR", key$outcome, key$group_id, key$action, "MV-Lasso")
    if (!is.null(lasso)) {
      lr <- with_log(extract_mv_estimates(lasso, "MV-Lasso", key, expos, n),
                     "MVMR", key$outcome, key$group_id, key$action, "MV-Lasso_extract")
      if (!is.null(lr)) mvmr_results[[length(mvmr_results) + 1L]] <- lr
    }
  }
  if (RUN_MV_MEDIAN && n > k + 2L) {
    median_fit <- with_log(MendelianRandomization::mr_mvmedian(
      ivw_input, iterations = MV_MEDIAN_ITERATIONS, seed = 314159265),
      "MVMR", key$outcome, key$group_id, key$action, "MV-Median")
    if (!is.null(median_fit)) {
      mr <- with_log(extract_mv_estimates(median_fit,
        paste0("MV-Median_bootstrap", MV_MEDIAN_ITERATIONS), key, expos, n),
        "MVMR", key$outcome, key$group_id, key$action, "MV-Median_extract")
      if (!is.null(mr)) mvmr_results[[length(mvmr_results) + 1L]] <- mr
    }
  }

  # Conditional instrument strength and modified Q from MVMR package.
  # Phenotypic correlations were supplied in the original MR_EC.R script
  # in the ordering e, testo, shbg. Reorder explicitly for our X matrix.
  # Legacy phenotypic correlations: approximate covariance sensitivity only.
  rho <- full_rho[[as.character(key$stratum)]][expos, expos, drop = FALSE]
  m_in <- MVMR::format_mvmr(BXGs = X, BYG = by, seBXGs = Xse,
                             seBYG = byse, RSID = v$SNP)
  gencov <- MVMR::phenocov_mvmr(rho, Xse)
  for (assumption in c("phenotypic_correlation", "zero_covariance")) {
    gc <- if (assumption == "phenotypic_correlation") gencov else 0
    f <- with_log(suppressWarnings(quiet_value(MVMR::strength_mvmr(m_in, gencov = gc))),
                  "MVMR", key$outcome, key$group_id, key$action,
                  paste0("conditional_F_", assumption))
    if (!is.null(f)) {
      f_values <- suppressWarnings(as.numeric(unlist(f, use.names = FALSE)))
      if (length(f_values) == k && all(is.finite(f_values))) {
        mvmr_conditional_f[[length(mvmr_conditional_f) + 1L]] <- data.table(
          outcome = key$outcome, group_id = key$group_id, analysis = key$analysis,
          stratum = key$stratum, action = as.integer(key$action),
          covariance_assumption = assumption, exposure = expos,
          conditional_F = f_values, n_instruments = n
        )
      } else {
        log_failure("MVMR", key$outcome, key$group_id, key$action,
                    paste0("conditional_F_", assumption),
                    paste("Unexpected result shape:", paste(dim(f), collapse = "x")))
      }
    }
    q_mod <- with_log(suppressWarnings(quiet_value(MVMR::pleiotropy_mvmr(m_in, gencov = gc))),
                      "MVMR", key$outcome, key$group_id, key$action,
                      paste0("modified_Q_", assumption))
    if (!is.null(q_mod)) {
      # Save the full returned object, including version-specific columns.
      qq <- with_log(as.data.table(as.data.frame(q_mod)),
                     "MVMR", key$outcome, key$group_id, key$action,
                     paste0("modified_Q_shape_", assumption))
      if (!is.null(qq) && nrow(qq) == 1L) {
        qq[, `:=`(outcome = key$outcome, group_id = key$group_id,
                  analysis = key$analysis, stratum = key$stratum,
                  action = as.integer(key$action),
                  covariance_assumption = assumption)]
        mvmr_diagnostics[[length(mvmr_diagnostics) + 1L]] <- qq
      }
    }
  }
}

# -------------------------------- Save output --------------------------------
# Exclude NULL list elements from optional-method extraction.
bind_nonempty <- function(z) {
  z <- Filter(Negate(is.null), z)
  if (!length(z)) return(data.table())
  data.table::rbindlist(z, fill = TRUE, use.names = TRUE)
}
results_svmr <- bind_nonempty(svmr_results)
results_mvmr <- bind_nonempty(mvmr_results)
heterogeneity_svmr <- bind_nonempty(svmr_heterogeneity)
pleiotropy_svmr <- bind_nonempty(svmr_intercept)
diagnostics_mvmr <- bind_nonempty(mvmr_diagnostics)
conditional_f_mvmr <- bind_nonempty(mvmr_conditional_f)
overview_svmr <- bind_nonempty(svmr_overview)
overview_mvmr <- bind_nonempty(mvmr_overview)
ivw_checks_mvmr <- bind_nonempty(mvmr_ivw_checks)
method_errors <- bind_nonempty(fit_log)
if (!ncol(method_errors)) {
  method_errors <- data.table(analysis = character(), outcome = character(),
                              group_id = character(), action = integer(),
                              method = character(), detail = character())
}

# Same tidy effect-column structure for both SVMR and MVMR.
results_svmr_tidy <- copy(results_svmr)
if (nrow(results_svmr_tidy)) {
  if ("b" %in% names(results_svmr_tidy)) setnames(results_svmr_tidy, "b", "beta")
  results_svmr_tidy[, exposure := hormone]
}
results_all_tidy <- bind_nonempty(list(results_svmr_tidy, results_mvmr))
if (nrow(results_all_tidy)) {
  preferred <- c("analysis", "outcome", "group_id", "stratum", "action", "exposure",
                 "method", "n_instruments", "beta", "se", "pval",
                 "ci_low", "ci_high", "OR", "OR_low", "OR_high")
  setcolorder(results_all_tidy,
              c(intersect(preferred, names(results_all_tidy)),
                setdiff(names(results_all_tidy), preferred)))
}

output_tables <- list(
  SVMR_results_all_methods = results_svmr_tidy,
  SVMR_heterogeneity = heterogeneity_svmr,
  SVMR_Egger_intercept = pleiotropy_svmr,
  SVMR_instrument_counts = overview_svmr,
  MVMR_results_all_methods = results_mvmr,
  MVMR_diagnostics = diagnostics_mvmr,
  MVMR_conditional_F = conditional_f_mvmr,
  MVMR_instrument_counts = overview_mvmr,
  MVMR_IVW_numerical_check = ivw_checks_mvmr,
  method_errors = method_errors,
  MR_results_combined_tidy = results_all_tidy
)
for (nm in names(output_tables)) {
  data.table::fwrite(output_tables[[nm]], file.path(out_dir, paste0(nm, ".csv")))
}
saveRDS(list(
  results = output_tables,
  harmonisation_directory = harmonisation_dir,
  parameters = list(RUN_MV_EGGER = RUN_MV_EGGER,
                    RUN_MV_LASSO = RUN_MV_LASSO,
                    RUN_MV_MEDIAN = RUN_MV_MEDIAN,
                    MV_MEDIAN_ITERATIONS = MV_MEDIAN_ITERATIONS,
                    rho = full_rho)
), file.path(out_dir, "MR_estimation_bundle.rds"))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "R_sessionInfo.txt"))
writeLines("Phenotypic-correlation conditional F uses original correlation matrices as an approximation; zero covariance is a sensitivity assumption, not validated. Re-estimate appropriate correlations/covariance if feasible.", file.path(out_dir,"covariance_NOTE.txt"))

cat("\n=== RUN COMPLETE ===\n")
cat("Harmonisation directory: ", harmonisation_dir, "\n", sep = "")
cat("Result directory: ", out_dir, "\n", sep = "")
cat("SVMR estimator rows: ", nrow(results_svmr_tidy), "\n", sep = "")
cat("MVMR estimator rows: ", nrow(results_mvmr), "\n", sep = "")
cat("Logged method errors: ", nrow(method_errors), "\n", sep = "")
cat("\n=== PRIMARY SVMR RESULTS (ACTION 2, WALD/IVW) ===\n")
if (nrow(results_svmr_tidy)) {
  print(results_svmr_tidy[
    which(results_svmr_tidy[["action"]] == 2L &
          results_svmr_tidy[["method_id"]] %in% c("mr_wald_ratio", "mr_ivw")),
    .(outcome, group_id, stratum, hormone, n_instruments, method, beta, se, pval, OR)
  ], nrows = Inf)
}
cat("\n=== PRIMARY MVMR RESULTS (ACTION 2, RANDOM-EFFECTS IVW) ===\n")
if (nrow(results_mvmr)) {
  print(results_mvmr[
    which(results_mvmr[["action"]] == 2L &
          results_mvmr[["method"]] == "MV-IVW_random"),
    .(outcome, group_id, exposure, n_instruments, beta, se, pval, OR)
  ], nrows = Inf)
}
cat("\nIMPORTANT: Inspect method_errors.csv and MVMR_conditional_F.csv before interpretation.\n")
