# make the estimates without adjusting for BMI

# run Tobit regression

# estradiol
library(parallel)
library(censReg)
library(broom)
estradiol_path <- "ESTRADIOL/NONRELATED/"
tobit_dir  <- "CLUMP_Okt10/CLUMP_dec10/TOBIT_jan29"
out_dir <- "CLUMP_Okt10/CLUMP_dec10/TOBIT_jan29/NO_BMI"
analyze_stratum_estradiol <- function(stratum){
  model_data <- data.frame(
    snp_id = character(), intercept = numeric(), slope = numeric(),
    se = numeric(), l95 = numeric(), u95 = numeric(),
    t_stat = numeric(), p_val = numeric(), stringsAsFactors = FALSE
  )
  for (chr in c(as.character(1:23))){
    print(paste0("Processing ", stratum, ", chr", chr))
    geno_file <- paste0(tobit_dir, "/", stratum, "_estradiol_chr", chr, "_Geno.raw")
    geno_data <- read.table(geno_file, header = TRUE)
    geno_data <- geno_data[, -c(1, 3:6)]

    pheno_covar <- read.table(paste0(estradiol_path, "/", stratum, "_nonrel.tsv"), header = TRUE, sep = "\t")
    merged_data <- merge(geno_data, pheno_covar, by = "IID")

    # depending on the stratum, the formula could be different
    if (stratum == "hrt") {
      covariates <- "age,smoke,hysterectomy,oophorectomy,PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10,batch_gene,Popn_Center"
    } else if (stratum == "post") {
      covariates <- "age,smoke,hysterectomy,oophorectomy,PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10,batch_gene,Popn_Center"
    } else if (stratum == "peri") {
      covariates <- "age,smoke,hysterectomy,using_OC,PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10,batch_gene,Popn_Center"
    } else {
      # pre
      covariates <- "age,smoke,pHighEst,PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10,batch_gene,Popn_Center"
    }
    covariates <- gsub(",", "+", covariates)
    for (i in 2:ncol(geno_data)) {
      snp <- colnames(geno_data)[i]
      formula <- as.formula(paste0("est_lev_tf2 ~ ", snp, " + ", covariates))

      tryCatch(
        {
          tb_mod <- censReg(formula, data = merged_data, left = min(merged_data$est_lev_tf2))
          cis <- confint(tb_mod)[snp, ]
          tobit_model <- tidy(tb_mod)

          new_row <- data.frame(
            snp_id = snp,
            intercept = tobit_model$estimate[1],
            slope = tobit_model$estimate[2],
            se = tobit_model$std.error[2],
            l95 = cis[1],
            u95 = cis[2],
            t_stat = tobit_model$statistic[2],
            p_val = tobit_model$p.value[2]
          )
          model_data <- rbind(model_data, new_row)
        },
        error = function(e) {
          message(sprintf("Failed on SNP %s in stratum %s: %s", snp, stratum, e$message))
          new_row <- data.frame(snp_id = snp, intercept = NA, slope = NA, se = NA, l95 = NA, u95 = NA, t_stat = NA, p_val = NA)
          model_data <- rbind(model_data, new_row)
        }
      )
    }
  }
  f_stat <- (model_data$slope)^2 / (model_data$se)^2
  model_data <- cbind(model_data, f_stat)
  out_file <- paste0(out_dir, "/", stratum, "_estradiol_tobit.txt")
  write.table(model_data, file = out_file, sep = "\t", row.names = FALSE, quote = FALSE)
  return(stratum)
}

num_cores <- detectCores() - 1
strata_list <- c("hrt", "post", "peri", "pre")
results <- mclapply(strata_list, analyze_stratum_estradiol, mc.cores = num_cores)



# testosterone
library(parallel)
library(censReg)
library(broom)
testo_path = "TESTOSTERONE/"
tobit_dir  <- "CLUMP_Okt10/CLUMP_dec10/TOBIT_jan29"
out_dir <- "CLUMP_Okt10/CLUMP_dec10/TOBIT_jan29/NO_BMI"
analyze_stratum_testosterone <- function(stratum){
  model_data <- data.frame(
    snp_if = character(), intercept = numeric(), slope = numeric(),
    se = numeric(), l95 = numeric(), u95 = numeric(),
    t_stat = numeric(), p_val = numeric(), stringsAsFactors = FALSE
  )
  for (chr in c(as.character(1:23))){
    print(paste0("Processing ", stratum, ", chr", chr))
    geno_file <- paste0(tobit_dir, "/", stratum, "_testo_chr", chr, "_Geno.raw")
    geno_data <- read.table(geno_file, header = TRUE)
    geno_data <- geno_data[, -c(1, 3:6)]

    pheno_covar_file <- paste0(testo_path, "/", stratum, "_covar_pheno.tsv")
    pheno_covar <- read.table(pheno_covar_file, header = TRUE, sep = "\t")
    merged_data <- merge(geno_data, pheno_covar, by = "IID")

    # depending on the stratum, the formula could be different
    if (stratum == "hrt") {
      covariates <- "age,smoke,hysterectomy,oophorectomy,PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10,batch_gene,Popn_Center"
    } else if (stratum == "post") {
      covariates <- "age,smoke,hysterectomy,oophorectomy,PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10,batch_gene,Popn_Center"
    } else if (stratum == "peri") {
      covariates <- "age,smoke,hysterectomy,using_OC,PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10,batch_gene,Popn_Center"
    } else {
      # premenopausal
      covariates <- "age,smoke,pHighEst,PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10,batch_gene,Popn_Center"
    }
    covariates <- gsub(",", "+", covariates)
    for (i in 2:ncol(geno_data)) {
      snp <- colnames(geno_data)[i]
      formula <- as.formula(paste0("testo_lev_tf2 ~ ", snp, " + ", covariates))

      tryCatch(
        {
          tb_mod <- censReg(formula, data = merged_data, left = min(merged_data$testo_lev_tf2))
          cis <- confint(tb_mod)[snp, ]
          tobit_model <- tidy(tb_mod)

          new_row <- data.frame(
            snp_id = snp,
            intercept = tobit_model$estimate[1],
            slope = tobit_model$estimate[2],
            se = tobit_model$std.error[2],
            l95 = cis[1],
            u95 = cis[2],
            t_stat = tobit_model$statistic[2],
            p_val = tobit_model$p.value[2]
          )
          model_data <- rbind(model_data, new_row)
        },
        error = function(e) {
          message(sprintf("Failed on SNP %s in stratum %s: %s", snp, stratum, e$message))
          new_row <- data.frame(snp_id = snp, intercept = NA, slope = NA, se = NA, l95 = NA, u95 = NA, t_stat = NA, p_val = NA)
          model_data <- rbind(model_data, new_row)
        }
      )
    }
  }
  f_stat <- (model_data$slope)^2 / (model_data$se)^2
  model_data <- cbind(model_data, f_stat)
  out_file <- paste0(out_dir, "/", stratum, "_testo_tobit.txt")
  write.table(model_data, file = out_file, sep = "\t", row.names = FALSE, quote = FALSE)
  return(stratum)
}
num_cores <- detectCores() - 1
strata_list <- c("hrt", "post", "peri", "pre")
results <- mclapply(strata_list, analyze_stratum_testosterone, mc.cores = num_cores)



# SHBG linear SNP associations

suppressPackageStartupMessages(library(data.table))
library(parallel)

shbg_path <- "SHBG"
geno_dir <- "CLUMP_Okt10/CLUMP_dec10/TOBIT_jan29"
out_dir <- "CLUMP_Okt10/CLUMP_dec10/TOBIT_jan29/NO_BMI"

target_snps_file <- NULL

strata_list <- c("hrt", "post", "peri", "pre")
chromosomes <- 1:23L      # 23 in original extraction denotes chr X
max_workers <- 4L         # one worker per stratum, maximum four

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- HELPER FUNCTIONS -----------------------------------------------------

# PLINK .raw dosage columns commonly look like rs123_A; the suffix identifies
# the allele whose copies are counted. This is only a matching convenience,
# NOT an allele-harmonisation step.
variant_key <- function(x) sub("_[ACGTacgt]$", "", trimws(as.character(x)))

normalise_iid <- function(x, origin) {
  x <- trimws(as.character(x))
  if (anyNA(x) || any(!nzchar(x))) {
    stop(origin, " has missing/blank IID values")
  }
  if (anyDuplicated(x)) {
    stop(origin, " has duplicated IID values; refusing many-to-many matching")
  }
  x
}

get_covariates <- function(stratum) {
  pcs <- paste0("PC", 1:10)
  switch(stratum,
    hrt  = c("age", "smoke", "hysterectomy", "oophorectomy",
             pcs, "batch_gene", "Popn_Center"),
    post = c("age", "smoke", "hysterectomy", "oophorectomy",
             pcs, "batch_gene", "Popn_Center"),
    peri = c("age", "smoke", "hysterectomy", "using_OC",
             pcs, "batch_gene", "Popn_Center"),
    pre  = c("age", "smoke", "pHighEst",
             pcs, "batch_gene", "Popn_Center"),
    stop("Unknown stratum: ", stratum))
}

read_shbg_phenotype <- function(stratum, covars) {
  path <- file.path(shbg_path, paste0(stratum, "_covar_pheno.tsv"))
  if (!file.exists(path)) stop("SHBG phenotype/covariate file missing: ", path)

  wanted <- c("IID", "shbg_lev_tf1", covars)
  ph <- fread(path, sep = "\t", data.table = FALSE, check.names = FALSE,
              colClasses = c(IID = "character"), showProgress = FALSE)
  missing <- setdiff(wanted, names(ph))
  if (length(missing)) {
    stop("Missing column(s) in ", path, ": ", paste(missing, collapse = ", "))
  }
  ph <- ph[, wanted, drop = FALSE]   # do not accidentally merge BMI or other traits
  ph$IID <- normalise_iid(ph$IID, path)
  if (!is.numeric(ph$shbg_lev_tf1)) {
    stop("shbg_lev_tf1 is not numeric in ", path)
  }
  ph
}

read_geno_raw <- function(path) {
  gt <- fread(path, data.table = FALSE, check.names = FALSE,
              colClasses = c(FID = "character", IID = "character"),
              na.strings = c("NA", ""), showProgress = FALSE)
  # PLINK --recode A / .raw convention:
  # FID IID PAT MAT SEX PHENOTYPE <one column per extracted SNP>
  if (ncol(gt) < 7L ||
      !identical(names(gt)[1:6],
                 c("FID", "IID", "PAT", "MAT", "SEX", "PHENOTYPE"))) {
    stop("Unexpected .raw format in ", path,
         " (expected FID IID PAT MAT SEX PHENOTYPE then dosage columns)")
  }
  gt$IID <- normalise_iid(gt$IID, path)
  if (anyDuplicated(names(gt))) stop("Duplicated .raw column names in ", path)
  gt
}

read_targets <- function(stratum) {
  if (is.null(target_snps_file)) return(NULL)
  if (!file.exists(target_snps_file)) {
    stop("Target SHBG SNP file not found: ", target_snps_file)
  }
  x <- fread(target_snps_file, data.table = FALSE, check.names = FALSE)
  if (!"snp_id" %in% names(x)) {
    stop("Target file must include a 'snp_id' column")
  }
  if ("stratum" %in% names(x)) x <- x[x$stratum == stratum, , drop = FALSE]
  values <- unique(trimws(as.character(x$snp_id)))
  values <- values[!is.na(values) & nzchar(values)]
  if (!length(values)) warning("No target SNPs provided for stratum ", stratum)
  values
}

empty_estimate <- function(raw_col, overlap_n, reason = NA_character_) {
  data.frame(snp_id = raw_col,
             intercept = NA_real_, slope = NA_real_, se = NA_real_,
             l95 = NA_real_, u95 = NA_real_, t_stat = NA_real_,
             p_val = NA_real_, f_stat = NA_real_,
             n_overlap = overlap_n, n_used = NA_integer_,
             status = if (is.na(reason)) "ok" else reason,
             stringsAsFactors = FALSE)
}

fit_one_snp <- function(raw_col, joined, model_formula) {
  out <- empty_estimate(raw_col, nrow(joined))
  tryCatch({
    dosage <- suppressWarnings(as.numeric(joined[[raw_col]]))
    bad <- !is.na(joined[[raw_col]]) & is.na(dosage)
    if (any(bad)) stop("Non-numeric genotype dosages")
    if (!any(is.finite(dosage))) stop("No non-missing genotype dosage")

    joined$SNP_dosage <- dosage
    fit <- lm(model_formula, data = joined, na.action = na.omit)
    tab <- summary(fit)$coefficients
    if (!"SNP_dosage" %in% rownames(tab)) {
      stop("SNP not estimable (monomorphic/collinear after complete-case filtering)")
    }
    ci <- confint(fit, parm = "SNP_dosage", level = 0.95)
    beta <- unname(tab["SNP_dosage", "Estimate"])
    se <- unname(tab["SNP_dosage", "Std. Error"])
    out$intercept <- if ("(Intercept)" %in% rownames(tab))
      unname(tab["(Intercept)", "Estimate"]) else NA_real_
    out$slope <- beta
    out$se <- se
    out$l95 <- unname(ci[1])
    out$u95 <- unname(ci[2])
    out$t_stat <- unname(tab["SNP_dosage", "t value"])
    out$p_val <- unname(tab["SNP_dosage", "Pr(>|t|)"])
    out$f_stat <- (beta / se)^2
    out$n_used <- stats::nobs(fit)
    out
  }, error = function(e) {
    message("  Skipped ", raw_col, ": ", conditionMessage(e))
    empty_estimate(raw_col, nrow(joined), conditionMessage(e))
  })
}

# Match IID safely: each original .raw row contributes at most one SHBG row.
# Crucially, take BOTH phenotype and covariates from the SHBG file, never the
# testosterone PHENOTYPE column or any covariate from its extraction.
join_geno_to_shbg <- function(gt, ph) {
  idx_in_pheno <- match(gt$IID, ph$IID)
  keep <- which(!is.na(idx_in_pheno))
  if (!length(keep)) stop("No overlapping IIDs between genotype and SHBG files")

  dose_cols <- names(gt)[-(1:6)]
  ph_matched <- ph[idx_in_pheno[keep], , drop = FALSE]
  geno_matched <- gt[keep, dose_cols, drop = FALSE]
  if (!identical(ph_matched$IID, gt$IID[keep])) {
    stop("Internal IID alignment check failed")
  }
  joined <- data.frame(ph_matched, geno_matched, check.names = FALSE)
  if (nrow(joined) != length(keep) || anyDuplicated(joined$IID)) {
    stop("Unexpected row expansion/duplication during IID matching")
  }
  joined
}

# ---- MAIN ANALYSIS --------------------------------------------------------

analyze_stratum_shbg <- function(stratum) {
  message("\n===== ", toupper(stratum), " =====")
  covars <- get_covariates(stratum)  # identical to your NO_BMI Tobit script
  ph <- read_shbg_phenotype(stratum, covars)
  model_formula <- reformulate(c("SNP_dosage", covars), response = "shbg_lev_tf1")
  target_ids <- read_targets(stratum)
  requested_keys <- if (is.null(target_ids)) NULL else variant_key(target_ids)

  result_blocks <- list()
  qc_blocks <- list()
  available_raw_cols <- character()
  processed <- 0L

  for (chr in chromosomes) {
    geno_file <- file.path(geno_dir,
                            paste0(stratum, "_chr", chr, "_Geno.raw"))
    if (!file.exists(geno_file)) {
      warning("Missing genotype extraction: ", geno_file,
              " (this chromosome will not be analysed)")
      qc_blocks[[length(qc_blocks) + 1L]] <- data.frame(
        stratum = stratum, chr = chr, status = "missing_raw_file",
        n_genotype = NA_integer_, n_shbg_pheno = nrow(ph),
        n_IID_overlap = NA_integer_, n_phenotype_observed = NA_integer_,
        n_SNPs_in_raw = NA_integer_, n_SNPs_analysed = 0L)
      next
    }

    message("Reading ", basename(geno_file))
    gt <- read_geno_raw(geno_file)
    raw_cols <- names(gt)[-(1:6)]
    available_raw_cols <- c(available_raw_cols, raw_cols)

    selected <- if (is.null(requested_keys)) raw_cols else
      raw_cols[variant_key(raw_cols) %in% requested_keys]
    if (anyDuplicated(variant_key(selected))) {
      stop("Multiple dosage columns for one target variant in ", geno_file,
           "; check allele orientation/variant IDs manually")
    }

    joined <- join_geno_to_shbg(gt, ph)
    n_observed_pheno <- sum(!is.na(joined$shbg_lev_tf1))
    message(sprintf("  Genotype N=%d; SHBG phenotype N=%d; IID overlap N=%d; observed SHBG N=%d; SNPs analysed=%d/%d",
                    nrow(gt), nrow(ph), nrow(joined), n_observed_pheno,
                    length(selected), length(raw_cols)))
    qc_blocks[[length(qc_blocks) + 1L]] <- data.frame(
      stratum = stratum, chr = chr, status = "ok",
      n_genotype = nrow(gt), n_shbg_pheno = nrow(ph),
      n_IID_overlap = nrow(joined), n_phenotype_observed = n_observed_pheno,
      n_SNPs_in_raw = length(raw_cols), n_SNPs_analysed = length(selected))

    if (length(selected)) {
      # Store only covariates, outcome and selected SNPs to reduce memory.
      joined <- joined[, c("IID", "shbg_lev_tf1", covars, selected), drop = FALSE]
      rows <- lapply(selected, fit_one_snp, joined = joined,
                     model_formula = model_formula)
      result_blocks[[length(result_blocks) + 1L]] <- do.call(rbind, rows)
      processed <- processed + length(selected)
    }
    rm(gt, joined)
    gc(verbose = FALSE)
  }

  if (!processed) stop("No genotype columns were analysed in ", stratum)
  results <- do.call(rbind, result_blocks)
  qc <- do.call(rbind, qc_blocks)
  rownames(results) <- NULL
  rownames(qc) <- NULL

  output_path <- file.path(out_dir, paste0(stratum, "_shbg_linear_from_testo_raw.txt"))
  qc_path <- file.path(out_dir, paste0(stratum, "_shbg_linear_genotype_overlap_QC.tsv"))
  fwrite(results, output_path, sep = "\t", quote = FALSE, na = "NA")
  fwrite(qc, qc_path, sep = "\t", quote = FALSE, na = "NA")

  if (!is.null(target_ids)) {
    possible_keys <- variant_key(available_raw_cols)
    target_match <- lapply(seq_along(target_ids), function(i) {
      m <- which(possible_keys == variant_key(target_ids[i]))
      data.frame(stratum = stratum, requested_snp_id = target_ids[i],
                 status = if (length(m) == 0) "NOT_IN_GENO_RAW" else
                   if (length(m) == 1) "found" else "AMBIGUOUS_MULTIPLE_COLUMNS",
                 raw_dosage_column = if (length(m) == 1) available_raw_cols[m] else NA_character_)
    })
    coverage <- do.call(rbind, target_match)
    if (is.null(coverage)) coverage <- data.frame(
      stratum = character(), requested_snp_id = character(),
      status = character(), raw_dosage_column = character())
    coverage_path <- file.path(out_dir, paste0(stratum, "_shbg_target_SNP_coverage.tsv"))
    fwrite(coverage, coverage_path, sep = "\t")
    missing <- coverage$requested_snp_id[coverage$status != "found"]
    if (length(missing)) {
      warning(stratum, ": ", length(missing), " target SHBG SNP(s) absent or ambiguous in testosterone .raw: ",
              paste(missing, collapse = ", "),
              ". Their effects CANNOT be recovered from these .raw files.")
    }
  }

  message("Saved ", nrow(results), " estimates to ", output_path)
  message("Saved per-chromosome matching QC to ", qc_path)
  list(stratum = stratum, output = output_path, n_estimates = nrow(results),
       n_success = sum(results$status == "ok"))
}

# Respect Slurm allocation when known and never exceed four workers.
slurm_cpus <- suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4")))
if (is.na(slurm_cpus) || slurm_cpus < 1L) slurm_cpus <- 4L
workers <- min(max_workers, length(strata_list), slurm_cpus)
message("Launching ", workers, " stratum worker(s)")

runs <- mclapply(strata_list, function(s) {
  tryCatch(analyze_stratum_shbg(s), error = function(e) {
    message("FATAL error in stratum ", s, ": ", conditionMessage(e))
    structure(list(stratum = s, reason = conditionMessage(e)), class = "shbg_run_error")
  })
}, mc.cores = workers)
print(runs)
if (any(vapply(runs, inherits, logical(1), "shbg_run_error"))) {
  stop("At least one stratum failed: inspect messages/QC above")
}
