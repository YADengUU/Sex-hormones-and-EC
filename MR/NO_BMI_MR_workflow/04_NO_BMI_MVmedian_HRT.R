# =============================================================================
# STEP 08A: CORRECTED MV-LASSO AUDIT, MV-MEDIAN, AND HRT INFLUENCE
# =============================================================================
# Reuses Step 2 action-2 harmonised SNPs and Step 3 validated estimates.
# Does NOT rematch, reclump, re-harmonise or exclude influential SNPs.
# Outputs are exploratory for HRT; cluster data are not used here.
# =============================================================================

root <- normalizePath(getwd(), mustWork = TRUE)
set.seed(314159265L)
harmonisation_dir <- file.path(root,"prepared","full")   # Optional explicit pin to CleanMR_harmonise_...
estimation_dir <- file.path(root,"results","full")      # Optional explicit pin to CleanMR_estimates_...
MODE <- "final"             # "pilot" (HRT + peri) or "final" (all MVMR2 + HRT)
PILOT_MEDIAN_ITERATIONS <- 300L
FINAL_MEDIAN_ITERATIONS <- 10000L
SEED <- 314159265L
RUN_MEDIAN <- TRUE

suppressPackageStartupMessages(library(data.table))
if (!requireNamespace("MendelianRandomization", quietly = TRUE)) {
  stop("Please install MendelianRandomization before running Step 08A")
}
stopifnot(MODE %in% c("pilot", "final"))
median_iter <- if (MODE == "pilot") PILOT_MEDIAN_ITERATIONS else FINAL_MEDIAN_ITERATIONS

latest_dir <- function(prefix, required) {
  opts <- list.dirs(root, recursive = FALSE, full.names = TRUE)
  opts <- opts[startsWith(basename(opts), prefix)]
  opts <- opts[vapply(opts, function(z) all(file.exists(file.path(z, required))), logical(1))]
  if (!length(opts)) stop("No complete directory: ", prefix, " under ", root)
  opts[which.max(file.info(opts)$mtime)]
}
if (is.null(harmonisation_dir)) harmonisation_dir <- latest_dir(
  "CleanMR_harmonise_", c("MVMR_harmonised_all_actions.csv", "SVMR_harmonised_all_actions.csv"))
if (is.null(estimation_dir)) estimation_dir <- latest_dir(
  "CleanMR_estimates_", c("MVMR_results_all_methods.csv", "SVMR_results_all_methods.csv", "MVMR_conditional_F.csv"))
cat("\nHarmonisation directory: ", harmonisation_dir,
    "\nEstimation directory: ", estimation_dir, "\n", sep = "")

mv_file <- file.path(harmonisation_dir, "MVMR_harmonised_all_actions.csv")
sv_file <- file.path(harmonisation_dir, "SVMR_harmonised_all_actions.csv")
mv_fit_file <- file.path(estimation_dir, "MVMR_results_all_methods.csv")
sv_fit_file <- file.path(estimation_dir, "SVMR_results_all_methods.csv")
F_file <- file.path(estimation_dir, "MVMR_conditional_F.csv")
mv <- fread(mv_file); sv <- fread(sv_file)
mv_fit <- fread(mv_fit_file); sv_fit <- fread(sv_fit_file)
cond_f <- fread(F_file)
truth <- function(z) !is.na(z) & toupper(as.character(z)) == "TRUE"
mv[, keep := truth(keep)]
sv[, keep := truth(keep)]
for (name in c("outcome", "group_id", "stratum", "action", "SNP", "keep",
               "beta_testo", "se_testo", "beta_shbg", "se_shbg",
               "beta_e", "se_e", "outcome_beta_aligned", "outcome_se")) {
  if (!name %in% names(mv)) stop("Missing MVMR column: ", name)
}
if (anyDuplicated(mv[, .(outcome, group_id, action, SNP)])) stop("Duplicate MVMR SNP key")
if (anyDuplicated(sv[, .(outcome, group_id, action, SNP)])) stop("Duplicate SVMR SNP key")

out_dir <- file.path(root, paste0("CleanMR_sensitivity_08A_", MODE, "_", format(Sys.time(), "%Y%m%d_%H%M%S")))
if (dir.exists(out_dir)) stop("Refusing to overwrite existing directory")
dir.create(out_dir, recursive = TRUE)
cat("Results directory: ", out_dir, "\n", sep = "")

slot_of <- function(obj, choices) {
  for (s in choices) {
    if (isS4(obj) && s %in% methods::slotNames(obj)) return(methods::slot(obj, s))
    if (is.list(obj) && s %in% names(obj)) return(obj[[s]])
  }
  NULL
}
extract_mv <- function(obj, ex, method) {
  b <- as.numeric(slot_of(obj, "Estimate"))
  se <- as.numeric(slot_of(obj, c("StdError.Est", "StdError")))
  p <- as.numeric(slot_of(obj, c("Pvalue.Est", "Pvalue")))
  if (length(b) != length(ex) || length(se) != length(ex) || length(p) != length(ex) ||
      any(!is.finite(b)) || any(!is.finite(se)) || any(se <= 0) || any(!is.finite(p))) {
    stop("Unexpected S4 slots from ", method, "; inspect method result")
  }
  data.table(exposure = ex, method = method, beta = b, se = se, pval = p,
             OR = exp(b), OR_low = exp(b - 1.96 * se), OR_high = exp(b + 1.96 * se))
}
fit_ivw <- function(X, y, yse) {
  n <- nrow(X); k <- ncol(X)
  if (n <= k || qr(X)$rank != k) stop("Underidentified/rank-deficient MVMR")
  w <- 1 / yse^2
  gram <- crossprod(X, sweep(X, 1, w, `*`))
  inv <- solve(gram)
  b <- as.vector(inv %*% crossprod(X, w * y))
  Q <- sum(w * (y - as.vector(X %*% b))^2)
  se <- sqrt(diag(inv) * max(1, Q / (n-k)))
  list(beta = b, se = se, Q = Q, Q_df = n - k,
       Q_pval = pchisq(Q, df = n-k, lower.tail = FALSE))
}

errors <- list(); method_res <- list(); lasso_audit <- list()
loo_rows <- list(); loo_sum <- list(); baseline_audit <- list()
logerr <- function(oc, gid, method, message) {
  errors[[length(errors)+1L]] <<- data.table(outcome=oc, group_id=gid, method=method, detail=as.character(message))
}
call_method <- function(expr, oc, gid, method) {
  tryCatch(expr, error=function(e) {logerr(oc, gid, method, conditionMessage(e)); NULL})
}

mod_keys <- unique(mv[action == 2L & keep == TRUE &
    (startsWith(group_id, "mvmr2_") | group_id == "mvmr3_hrt"),
    .(outcome, group_id, stratum)])
setorder(mod_keys, outcome, stratum, group_id)
if (nrow(mod_keys) != 8L) stop("Expected six full MVMR2 and two HRT MVMR3 models")
if (MODE == "pilot") mod_keys <- mod_keys[stratum %in% c("peri", "hrt")]

for (i in seq_len(nrow(mod_keys))) {
  krow <- mod_keys[i]
  oc <- as.character(krow$outcome); gid <- as.character(krow$group_id)
  v <- mv[outcome == oc & group_id == gid & action == 2L & keep == TRUE]
  setorder(v, SNP)
  ex <- if (gid == "mvmr3_hrt") c("testo", "shbg", "e") else c("testo", "shbg")
  X <- as.matrix(v[, paste0("beta_", ex), with = FALSE])
  Xse <- as.matrix(v[, paste0("se_", ex), with = FALSE])
  storage.mode(X) <- "double"; storage.mode(Xse) <- "double"
  colnames(X) <- colnames(Xse) <- ex
  y <- as.numeric(v$outcome_beta_aligned); yse <- as.numeric(v$outcome_se)
  if (anyNA(X) || anyNA(Xse) || anyNA(y) || anyNA(yse) ||
      any(!is.finite(X)) || any(!is.finite(Xse)) || any(!is.finite(y)) ||
      any(!is.finite(yse)) || any(Xse <= 0) || any(yse <= 0)) {
    stop("Invalid retained summary statistics: ", oc, "/", gid)
  }
  ind <- fit_ivw(X, y, yse)
  base <- mv_fit[outcome == oc & group_id == gid & action == 2L & method == "MV-IVW_random"]
  if (nrow(base) != length(ex) || !setequal(base$exposure, ex)) stop("Missing baseline: ", oc, gid)
  base <- base[match(ex, exposure)]
  diff <- max(abs(ind$beta - base$beta), abs(ind$se - base$se))
  baseline_audit[[length(baseline_audit)+1L]] <- data.table(
    outcome=oc, group_id=gid, n_SNPs=nrow(v), exposure=ex,
    beta_independent=ind$beta, beta_saved=base$beta,
    se_independent=ind$se, se_saved=base$se,
    beta_abs_delta=abs(ind$beta-base$beta), se_abs_delta=abs(ind$se-base$se))
  if (!is.finite(diff) || diff > 1e-7) stop("IVW baseline disagrees; stop and investigate: ", oc, gid)
  input <- MendelianRandomization::mr_mvinput(
    bx=X, bxse=Xse, by=y, byse=yse,
    exposure=ex, outcome=oc, snps=v$SNP)

  # MV-Lasso was already run in Step 3. This is an independent rerun/check.
  ls <- call_method(MendelianRandomization::mr_mvlasso(input, orientate=1), oc, gid, "MV-Lasso")
  if (!is.null(ls)) {
    zr <- call_method(extract_mv(ls, ex, "MV-Lasso"), oc, gid, "MV-Lasso_extract")
    if (!is.null(zr)) {
      zr[, `:=`(outcome=oc, group_id=gid, stratum=krow$stratum, n_SNPs=nrow(v), mode=MODE)]
      method_res[[length(method_res)+1L]] <- zr
      ref <- mv_fit[outcome==oc & group_id==gid & action==2L & method=="MV-Lasso"]
      if (nrow(ref)!=length(ex)) stop("Saved Step 3 MV-Lasso missing: ", oc,gid)
      ref <- ref[match(ex, exposure)]
      ad <- abs(zr$beta-ref$beta)
      lasso_audit[[length(lasso_audit)+1L]] <- data.table(
        outcome=oc, group_id=gid, exposure=ex, current_beta=zr$beta,
        original_corrected_beta=ref$beta, abs_delta=ad,
        se_abs_delta=abs(zr$se-ref$se))
      if (max(ad, abs(zr$se-ref$se)) > 1e-7) {
        stop("MV-Lasso rerun does not match Step 3: ", oc, gid)
      }
    }
  }

  if (RUN_MEDIAN) {
    med <- call_method(MendelianRandomization::mr_mvmedian(input,
      iterations=median_iter, seed=SEED), oc, gid, "MV-Median")
    if (!is.null(med)) {
      zr <- call_method(extract_mv(med, ex, "MV-Median"), oc, gid, "MV-Median_extract")
      if (!is.null(zr)) {
        zr[, `:=`(outcome=oc, group_id=gid, stratum=krow$stratum,
                 n_SNPs=nrow(v), mode=MODE, bootstrap_iterations=median_iter)]
        method_res[[length(method_res)+1L]] <- zr
      }
    }
  }

  if (gid == "mvmr3_hrt") {
    for (j in seq_len(nrow(v))) {
      subset_index <- setdiff(seq_len(nrow(v)), j)
      fit <- call_method(fit_ivw(X[subset_index,,drop=FALSE], y[subset_index],
                        yse[subset_index]), oc, gid, "HRT_MVMR_LOO")
      if (is.null(fit)) next
      p <- 2*pnorm(-abs(fit$beta/fit$se))
      loo_rows[[length(loo_rows)+1L]] <- data.table(
        outcome=oc, group_id=gid, removed_SNP=v$SNP[j], exposure=ex,
        n_remaining=nrow(v)-1L, beta_full=ind$beta, se_full=ind$se,
        beta_LOO=fit$beta, se_LOO=fit$se, pval_LOO=p,
        sign_reversal=sign(fit$beta)!=sign(ind$beta),
        Q_LOO=fit$Q, Q_df_LOO=fit$Q_df, Q_pval_LOO=fit$Q_pval)
    }
  }
  cat("Completed ", oc, "/", gid, " (n=", nrow(v), ")\n", sep="")
}

# Full primary HRT SVMR estimates are already available; do not invent Egger or
# MR-PRESSO for one-/two-SNP analyses. Explicitly enumerate method feasibility.
sv_hrt <- copy(sv_fit[stratum=="hrt" & action==2L])
sv_counts <- sv[outcome %in% c("mixed","type1") & stratum=="hrt" & action==2L,
                .(n_instruments=sum(keep)), by=.(outcome, stratum, hormone)]
if (nrow(sv_counts)!=6L) stop("Expected six HRT SVMR outcome-by-hormone groups")
sv_counts[, `:=`(IVW_or_Wald_available = n_instruments >= 1L,
                 weighted_median_supported = n_instruments >= 3L,
                 Egger_supported = n_instruments >= 4L,
                 PRESSO_supported_by_IV_count = n_instruments >= 4L)]

# Simple IVW LOOs for HRT testosterone (five instruments). With two SHBG IVs,
# removing one leaves only a Wald ratio and is not a like-for-like IVW check.
for (oc in c("mixed", "type1")) {
  v <- sv[outcome==oc & stratum=="hrt" & hormone=="testo" & action==2L & keep==TRUE]
  setorder(v, SNP)
  if (nrow(v)!=5L) stop("Unexpected HRT testosterone SVMR instrument count")
  x <- v$exposure_beta; y <- v$outcome_beta_aligned; yse <- v$outcome_se
  ivw1 <- function(ix) {
    w <- 1/yse[ix]^2; bx<-x[ix]; by<-y[ix]; n<-length(ix)
    b <- sum(w*bx*by)/sum(w*bx^2)
    Q <- sum(w*(by-b*bx)^2)
    se<-sqrt(max(1,Q/(n-1))/sum(w*bx^2))
    list(beta=b,se=se,Q=Q)
  }
  full<-ivw1(seq_along(x))
  sv_base<-sv_fit[outcome==oc & stratum=="hrt" & hormone=="testo" &
                  action==2L & method_id=="mr_ivw"]
  if (nrow(sv_base)!=1L || max(abs(c(full$beta-sv_base$beta,full$se-sv_base$se)))>1e-7)
    stop("HRT testosterone SVMR baseline mismatch: ",oc)
  for (i in seq_len(nrow(v))) {
    f<-ivw1(setdiff(seq_len(nrow(v)),i))
    loo_rows[[length(loo_rows)+1L]] <- data.table(
      outcome=oc, group_id="svmr_hrt_testo", removed_SNP=v$SNP[i],
      exposure="testo", n_remaining=4L, beta_full=full$beta,
      se_full=full$se, beta_LOO=f$beta, se_LOO=f$se,
      pval_LOO=2*pnorm(-abs(f$beta/f$se)),
      sign_reversal=sign(f$beta)!=sign(full$beta),
      Q_LOO=f$Q, Q_df_LOO=3L,
      Q_pval_LOO=pchisq(f$Q, df=3L, lower.tail=FALSE))
  }
}

binding <- function(z, prototype) if(length(z)) rbindlist(z, fill=TRUE) else as.data.table(prototype)
res <- binding(method_res, data.table(outcome=character(),group_id=character(),exposure=character(), method=character()))
lasso_check <- binding(lasso_audit, data.table(outcome=character(),group_id=character(),exposure=character()))
base_check <- binding(baseline_audit, data.table(outcome=character(),group_id=character(),exposure=character()))
loo <- binding(loo_rows, data.table(outcome=character(),group_id=character(),removed_SNP=character(),exposure=character()))
if (nrow(loo)) {
  loo_summary <- loo[, .(
    n_deleted=.N,
    n_sign_reversals=sum(sign_reversal),
    n_pvalue_below_005=sum(pval_LOO<0.05),
    max_beta_delta=max(abs(beta_LOO-beta_full)),
    worst_delta_SNP=removed_SNP[which.max(abs(beta_LOO-beta_full))],
    max_LOO_SE=max(se_LOO),
    SNP_with_max_SE=removed_SNP[which.max(se_LOO)]),
    by=.(outcome,group_id,exposure)]
} else {
  loo_summary<-data.table(outcome=character(),group_id=character(),exposure=character())
}
fail <- binding(errors, data.table(outcome=character(),group_id=character(),method=character(),detail=character()))
fwrite(res, file.path(out_dir,"08A_MVMR_Lasso_and_Median.csv"))
fwrite(lasso_check, file.path(out_dir,"08A_Lasso_reproducibility.csv"))
fwrite(base_check, file.path(out_dir,"08A_IVW_baseline_validation.csv"))
fwrite(loo, file.path(out_dir,"08A_HRT_LOO_per_SNP.csv"))
fwrite(loo_summary, file.path(out_dir,"08A_HRT_LOO_summary.csv"))
fwrite(sv_hrt, file.path(out_dir,"08A_HRT_SVMR_existing_methods.csv"))
fwrite(sv_counts, file.path(out_dir,"08A_HRT_SVMR_method_feasibility.csv"))
fwrite(mv_fit[stratum=="hrt" & group_id=="mvmr3_hrt"],
       file.path(out_dir,"08A_HRT_MVMR_existing_actions_and_methods.csv"))
fwrite(cond_f[stratum=="hrt" & group_id=="mvmr3_hrt"],
       file.path(out_dir,"08A_HRT_existing_conditional_F.csv"))
fwrite(fail, file.path(out_dir,"08A_method_errors.csv"))
fwrite(data.table(source=c("mode","median_iterations","harmonisation_dir","estimation_dir",
                          "MVMR_harmonised_md5","SVMR_harmonised_md5","MVMR_results_md5",
                          "seed","MendelianRandomization_version"),
   value=c(MODE,as.character(median_iter),harmonisation_dir,estimation_dir,
           unname(tools::md5sum(mv_file)), unname(tools::md5sum(sv_file)),
           unname(tools::md5sum(mv_fit_file)), as.character(SEED),
           as.character(utils::packageVersion("MendelianRandomization")))),
   file.path(out_dir,"08A_run_settings.csv"))
writeLines(capture.output(sessionInfo()), file.path(out_dir,"R_sessionInfo.txt"))
cat("\nStep 08A completed in: ",out_dir,
    "\nMethod errors: ",nrow(fail),
    "\nLasso checks: ",nrow(lasso_check),"\n",sep="")
