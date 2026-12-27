# Step 11: reconstruct the original master-clump lineage, then audit strength.
# No new clumping, no silent SNP substitution or removal, no causal estimation.
suppressPackageStartupMessages(library(data.table))
if (!requireNamespace("MVMR", quietly=TRUE)) stop("Install MVMR")
root <- normalizePath(getwd(),mustWork=TRUE)
base <- file.path(root,"results","mrclust_no_bmi","followup")
prep <- file.path(base,"prepared_svmr")
run_dir <- file.path(base,"mapping")
# EDIT only if your existing master_clump folder was moved.
master_dir <- file.path(dirname(root),"master_clump")
if(dir.exists(run_dir)) stop("Archive existing Step 11 mapping directory first")
ACTION <- 2L
MIN_CLUSTER_N_FOR_FOLLOWUP <- 4L
is_true <- function(x) !is.na(x) & toupper(as.character(x))=="TRUE"
clean_id <- function(x) sub("_[0-9]+$","",trimws(as.character(x)))
all_assigned <- fread(file.path(prep,"all_assigned_SNPs.csv"),colClasses=c(cluster_class="character",cluster_BMI="character"))
ss <- fread(file.path(prep,"selected_SNPs.csv"),colClasses=c(cluster_class="character",cluster_BMI="character"))
meta <- fread(file.path(prep,"selection_summary.csv"))
stopifnot(nrow(meta)==16L)
A <- all_assigned[,.(outcome,stratum,hormone,cluster_class=cluster_BMI,cluster_label,SNP_cluster_original=SNP,posterior=probability)]
A[,`:=`(selection_arm="A_original_all_assigned",subset_id=paste0("A_class_",cluster_class))]
# B excludes the exploratory 2-SNP cluster; both core and discovery sensitivity
# selections are included for the two initialisation-sensitive models.
B <- ss[!is_true(exploratory_small_cluster),.(outcome,stratum,hormone,cluster_class=cluster_BMI,cluster_label,SNP_cluster_original=SNP,posterior=probability,selection_role)]
B[,`:=`(selection_arm=ifelse(selection_role=="core","B_stable_core","B_high_confidence"),subset_id=paste0(cluster_label,"_",selection_role))]
selected <- rbindlist(list(A,B),fill=TRUE)
stopifnot(!anyDuplicated(selected[,.(outcome,stratum,hormone,selection_arm,subset_id,SNP_cluster_original)]))
# ------------- RECONSTRUCT ORIGINAL MASTER CLUMP MAPPING --------------------
chr_names <- c(as.character(1:22), "X")
clump_files <- file.path(master_dir,
                         paste0("master_clump_chr", chr_names, ".clumps"))
if (!all(file.exists(clump_files))) {
  stop("Missing original master clump files:\n",
       paste(clump_files[!file.exists(clump_files)], collapse = "\n"))
}
clumps <- rbindlist(lapply(seq_along(clump_files), function(i) {
  z <- as.data.table(read.table(clump_files[i], header = TRUE,
                                comment.char = "", fill = TRUE,
                                stringsAsFactors = FALSE, check.names = FALSE))
  if (!all(c("ID", "SP2") %in% names(z))) {
    stop("Missing PLINK ID/SP2 in ", clump_files[i])
  }
  data.table(master_SNP = clean_id(z[["ID"]]),
             SP2_raw = as.character(z[["SP2"]]))
}), fill = TRUE)
clumps <- clumps[which(!is.na(clumps[["master_SNP"]]) &
                        nzchar(clumps[["master_SNP"]]))]
proxy_lists <- strsplit(ifelse(is.na(clumps[["SP2_raw"]]), "",
                               clumps[["SP2_raw"]]), ",", fixed = TRUE)
proxy_map <- data.table(
  source_SNP = clean_id(gsub("\\([^)]*\\)", "",
                             unlist(proxy_lists, use.names = FALSE), perl = TRUE)),
  master_SNP = rep(clumps[["master_SNP"]], lengths(proxy_lists)),
  mapping_origin = "SP2_proxy"
)
proxy_map <- proxy_map[which(!is.na(proxy_map[["source_SNP"]]) &
  nzchar(proxy_map[["source_SNP"]]) &
  !toupper(proxy_map[["source_SNP"]]) %in% c("NONE", "NA", "."))]
self_map <- data.table(source_SNP = clumps[["master_SNP"]],
                       master_SNP = clumps[["master_SNP"]],
                       mapping_origin = "master_self")
map_candidates <- unique(rbindlist(list(proxy_map, self_map)))
master_map <- map_candidates[, {
  masters <- unique(master_SNP)
  self <- unique(master_SNP[master_SNP == source_SNP[1]])
  winner <- if (length(self) == 1L) self else
    if (length(masters) == 1L) masters else NA_character_
  .(mapped_master_SNP = winner,
    n_candidate_masters = length(masters),
    ambiguous_proxy = length(masters) > 1L && length(self) == 0L,
    used_self_mapping = length(self) == 1L)
}, by = source_SNP]

# ------------------ HARMONISED MVMR2 REFERENCE -------------------------------
mv_file <- file.path(root,"prepared","full",
                     "MVMR_harmonised_all_actions.csv")
if (!file.exists(mv_file)) stop("Missing MVMR file: ", mv_file)
mv <- fread(mv_file, showProgress = FALSE)
needed_mv <- c("outcome", "stratum", "group_id", "analysis", "action",
               "SNP", "keep", "beta_testo", "se_testo", "beta_shbg",
               "se_shbg", "outcome_beta_aligned", "outcome_se")
if (length(setdiff(needed_mv, names(mv)))) {
  stop("MVMR file missing fields: ", paste(setdiff(needed_mv, names(mv)), collapse = ", "))
}
mv2 <- copy(mv[which(mv[["analysis"]] == "MVMR_two" &
  mv[["action"]] == ACTION & mv[["stratum"]] %in% c("post", "peri", "pre"))])
if (anyDuplicated(mv2[, .(outcome, stratum, SNP)])) {
  stop("Duplicate harmonised MVMR2 SNP within outcome/stratum")
}
mv2[, keep := is_true(keep)]
mv2[, lookup_key := paste(outcome, stratum, SNP, sep = "|")]

# ------------------ AUDIT EACH ORIGINAL-SOURCE SNP --------------------------
audit <- merge(selected, master_map, by.x = "SNP_cluster_original",
               by.y = "source_SNP", all.x = TRUE, sort = FALSE)
audit[, lookup_source := paste(outcome, stratum, SNP_cluster_original, sep = "|")]
audit[, direct_in_MVMR2 := lookup_source %in% mv2[["lookup_key"]]]
audit[, mapping_rule := fifelse(!is.na(mapped_master_SNP),
                                "master_clump", "not_mapped")]
fallback <- which(is.na(audit[["mapped_master_SNP"]]) &
                  audit[["direct_in_MVMR2"]] &
                  (is.na(audit[["ambiguous_proxy"]]) |
                     !audit[["ambiguous_proxy"]]))
if (length(fallback)) {
  audit[fallback, mapped_master_SNP := SNP_cluster_original]
  audit[fallback, mapping_rule := "direct_MVMR2_no_clump_record"]
}
audit[, lookup_master := paste(outcome, stratum, mapped_master_SNP, sep = "|")]
mi <- match(audit[["lookup_master"]], mv2[["lookup_key"]])
audit[, master_in_MVMR2 := !is.na(mi)]
audit[, master_kept_action2 := mv2[["keep"]][mi]]
audit[, mapping_status := fifelse(
  is.na(mapped_master_SNP),
  fifelse(!is.na(ambiguous_proxy) & ambiguous_proxy,
          "ambiguous_proxy_mapping", "no_master_clump_mapping"),
  fifelse(!master_in_MVMR2, "mapped_master_not_in_MVMR2_set",
          fifelse(is.na(master_kept_action2) | !master_kept_action2,
                  "mapped_master_not_kept_action2", "available_for_audited_subset")))]

# Validate mapping for every shared source SNP against the prior audit, regardless
# of which old subset it occurred in. New source SNPs use the same clump files.
old_audit <- fread("NO_BMI_original_source_to_master_audit.csv")
k <- c("outcome","stratum","hormone","SNP_cluster_original")
cols <- c(k,"mapped_master_SNP","mapping_status")
x <- unique(old_audit[,..cols]); y <- unique(audit[,..cols])
stopifnot(!anyDuplicated(x[,..k]),!anyDuplicated(y[,..k]))
reconciliation <- merge(x,y,by=k,all=TRUE,suffixes=c("_old","_new"))
reconciliation[,shared_source:=!is.na(mapping_status_old)&!is.na(mapping_status_new)]
same_value <- function(x,y) (is.na(x)&is.na(y))|(!is.na(x)&!is.na(y)&x==y)
reconciliation[,same_mapping:=same_value(mapped_master_SNP_old,mapped_master_SNP_new)&same_value(mapping_status_old,mapping_status_new)]
if(any(reconciliation[shared_source==TRUE,same_mapping==FALSE])) stop("Original master mapping disagrees for a shared source SNP; inspect clump files")
subset_summary <- audit[, .(
  n_source_SNPs = .N,
  n_direct_matches = sum(direct_in_MVMR2),
  n_unique_available_masters = uniqueN(
    mapped_master_SNP[mapping_status == "available_for_audited_subset"]),
  n_unavailable = sum(mapping_status != "available_for_audited_subset"),
  n_ambiguous = sum(mapping_status == "ambiguous_proxy_mapping"),
  n_not_in_current_MVMR2 = sum(mapping_status == "mapped_master_not_in_MVMR2_set"),
  n_dropped_by_action2 = sum(mapping_status == "mapped_master_not_kept_action2"),
  source_cluster_below_4 = .N < MIN_CLUSTER_N_FOR_FOLLOWUP
), by = .(selection_arm, outcome, stratum, hormone, cluster_class, subset_id)]
setorder(subset_summary, outcome, stratum, selection_arm, hormone, cluster_class)

# ------------------ PAIR T AND SHBG CLUSTERS (NO MIXING) --------------------
t_groups <- subset_summary[which(subset_summary[["hormone"]] == "testo")]
s_groups <- subset_summary[which(subset_summary[["hormone"]] == "shbg")]
t_groups[, family := ifelse(selection_arm == "A_original_all_assigned", "A", "B")]
s_groups[, family := ifelse(selection_arm == "A_original_all_assigned", "A", "B")]
t_groups[, group_key := paste(outcome, stratum, selection_arm, subset_id, sep = "|")]
s_groups[, group_key := paste(outcome, stratum, selection_arm, subset_id, sep = "|")]
t_pairs <- t_groups[, .(outcome, stratum, family,
  t_selection_arm = selection_arm, t_class = cluster_class,
  t_subset = subset_id, t_key = group_key, t_source_n = n_source_SNPs,
  t_source_small = source_cluster_below_4)]
s_pairs <- s_groups[, .(outcome, stratum, family,
  s_selection_arm = selection_arm, s_class = cluster_class,
  s_subset = subset_id, s_key = group_key, s_source_n = n_source_SNPs,
  s_source_small = source_cluster_below_4)]
pairs <- merge(t_pairs, s_pairs,
               by = c("outcome", "stratum", "family"),
               allow.cartesian = TRUE, sort = TRUE)
if (!nrow(pairs)) stop("No matched testosterone + SHBG cluster combinations")
pairs[, scenario_id := paste(outcome, stratum, family,
                              paste0("testo_", t_subset),
                              paste0("shbg_", s_subset), sep = "__")]
if (anyDuplicated(pairs[["scenario_id"]])) stop("Scenario ID collision")

# The original source of F covariance estimates, with ordering T then SHBG.
rho_t_shbg <- c(post = -0.01385, peri = -0.04108, pre = -0.07444)

all_model_snps <- list()
strength_results <- list()
scenario_summary <- list()
errors <- list()
for (i in seq_len(nrow(pairs))) {
  p <- pairs[i]
  ref_t <- audit[which(audit[["outcome"]] == p$outcome &
                         audit[["stratum"]] == p$stratum &
                         audit[["selection_arm"]] == p$t_selection_arm &
                         audit[["subset_id"]] == p$t_subset &
                         audit[["hormone"]] == "testo")]
  ref_s <- audit[which(audit[["outcome"]] == p$outcome &
                         audit[["stratum"]] == p$stratum &
                         audit[["selection_arm"]] == p$s_selection_arm &
                         audit[["subset_id"]] == p$s_subset &
                         audit[["hormone"]] == "shbg")]
  mt <- unique(ref_t[["mapped_master_SNP"]][
    ref_t[["mapping_status"]] == "available_for_audited_subset"])
  ms <- unique(ref_s[["mapped_master_SNP"]][
    ref_s[["mapping_status"]] == "available_for_audited_subset"])
  masters <- sort(unique(c(mt, ms)))
  full_idx <- which(mv2[["outcome"]] == p$outcome &
                    mv2[["stratum"]] == p$stratum & mv2[["keep"]])
  full <- mv2[full_idx]
  idx <- match(masters, full[["SNP"]])
  if (anyNA(idx)) stop("Mapped SNP unavailable despite audit: ", p$scenario_id)
  d <- full[idx]
  if (anyDuplicated(d[["SNP"]])) stop("Duplicate master in scenario: ", p$scenario_id)
  d[, `:=`(scenario_id = p$scenario_id,
           source_testo_cluster = SNP %in% mt,
           source_shbg_cluster = SNP %in% ms,
           selection_family = p$family)]
  all_model_snps[[length(all_model_snps) + 1L]] <- d[, .(
    scenario_id, outcome, stratum, selection_family,
    SNP, source_testo_cluster, source_shbg_cluster,
    beta_testo, se_testo, beta_shbg, se_shbg,
    outcome_beta_aligned, outcome_se, keep,
    reference_effect_allele, reference_other_allele)]

  n <- nrow(d)
  scenario_summary[[length(scenario_summary) + 1L]] <- data.table(
    scenario_id = p$scenario_id, selection_family = p$family,
    outcome = p$outcome, stratum = p$stratum,
    t_subset = p$t_subset, s_subset = p$s_subset,
    t_source_n = p$t_source_n, s_source_n = p$s_source_n,
    t_source_below_4 = p$t_source_small,
    s_source_below_4 = p$s_source_small,
    n_testosterone_masters = length(mt), n_SHBG_masters = length(ms),
    n_shared_masters = length(intersect(mt, ms)),
    n_union_kept = n, n_removed_or_unavailable_source_rows =
      sum(ref_t[["mapping_status"]] != "available_for_audited_subset") +
      sum(ref_s[["mapping_status"]] != "available_for_audited_subset"),
    n_master_representatives_substituted = sum(d[["SNP"]] %in%
      c(ref_t[["mapped_master_SNP"]][ref_t[["SNP_cluster_original"]] !=
          ref_t[["mapped_master_SNP"]]],
        ref_s[["mapped_master_SNP"]][ref_s[["SNP_cluster_original"]] !=
          ref_s[["mapped_master_SNP"]]])),
    n_exposures = 2L
  )
  if (n <= 2L) {
    errors[[length(errors) + 1L]] <- data.table(
      scenario_id = p$scenario_id, method = "conditional_F",
      reason = paste("Insufficient instruments:", n))
    next
  }
  X <- as.matrix(d[, .(beta_testo, beta_shbg)])
  SX <- as.matrix(d[, .(se_testo, se_shbg)])
  storage.mode(X) <- storage.mode(SX) <- "double"
  if (any(!is.finite(X)) || any(!is.finite(SX)) || any(SX <= 0) ||
      any(!is.finite(d[["outcome_beta_aligned"]])) ||
      any(!is.finite(d[["outcome_se"]])) ||
      any(d[["outcome_se"]] <= 0)) {
    errors[[length(errors) + 1L]] <- data.table(
      scenario_id = p$scenario_id, method = "conditional_F",
      reason = "Nonfinite association or non-positive SE")
    next
  }
  if (qr(X)$rank < 2L) {
    errors[[length(errors) + 1L]] <- data.table(
      scenario_id = p$scenario_id, method = "conditional_F",
      reason = "Rank deficient exposure matrix")
    next
  }
  m_in <- MVMR::format_mvmr(
    BXGs = X, BYG = d[["outcome_beta_aligned"]],
    seBXGs = SX, seBYG = d[["outcome_se"]], RSID = d[["SNP"]])
  rr <- unname(rho_t_shbg[[as.character(p$stratum)]])
  rho <- matrix(c(1, rr, rr, 1), nrow = 2L, byrow = TRUE)
  gc <- MVMR::phenocov_mvmr(rho, SX)
  for (assumption in c("phenotypic_correlation", "zero_covariance")) {
    xx <- tryCatch(suppressWarnings(MVMR::strength_mvmr(
      m_in, gencov = if (assumption == "phenotypic_correlation") gc else 0)),
      error = function(e) e)
    if (inherits(xx, "error")) {
      errors[[length(errors) + 1L]] <- data.table(
        scenario_id = p$scenario_id, method = paste0("F_", assumption),
        reason = conditionMessage(xx))
      next
    }
    f <- suppressWarnings(as.numeric(unlist(xx, use.names = FALSE)))
    if (length(f) != 2L || any(!is.finite(f))) {
      errors[[length(errors) + 1L]] <- data.table(
        scenario_id = p$scenario_id, method = paste0("F_", assumption),
        reason = paste("Unexpected F result:", paste(f, collapse = ", ")))
      next
    }
    strength_results[[length(strength_results) + 1L]] <- data.table(
      scenario_id = p$scenario_id, outcome = p$outcome, stratum = p$stratum,
      selection_family = p$family,
      covariance_assumption = assumption, exposure = c("testo", "shbg"),
      conditional_F = f, n_instruments = n,
      F_above_10 = f > 10)
  }
}

subset_summary <- copy(subset_summary)
scenarios <- rbindlist(scenario_summary, use.names = TRUE, fill = TRUE)
models <- rbindlist(all_model_snps, use.names = TRUE, fill = TRUE)
strength <- rbindlist(strength_results, use.names = TRUE, fill = TRUE)
failures <- if (length(errors)) rbindlist(errors, use.names = TRUE, fill = TRUE) else
  data.table(scenario_id = character(), method = character(), reason = character())

# Each mapped scenario must contain the union of its individual master sets.
if (nrow(models) && anyDuplicated(models[, .(scenario_id, SNP)])) {
  stop("Duplicate master SNP inside a proposed two-exposure scenario")
}


# Stable labels for downstream estimates. An unchanged source membership is
# not sufficient: compare the actual unique master SNPs.
stopifnot(nrow(scenarios)==18L, sum(scenarios$selection_family=="A")==8L)
old_pairs <- fread(file.path(root,"baseline","dual_selection_pair_feasibility.csv"))
old_mv <- fread(file.path(root,"baseline","fixed_cluster_MVMR.csv"))
# Translate each new B role to the old SVMR subset identifier when available.
old_subset <- function(oc,st,hm,subid) {
  lab<-sub("_(HP|core)$","",subid); role<-sub("^.*_","",subid)
  z<-meta[outcome==oc & stratum==st & hormone==hm & cluster_label==lab & selection_role==role]
  if(nrow(z)!=1L||is.na(z$old_group_id)) return(NA_character_)
  sub("^svmr_cluster__[^_]+__[^_]+__[^_]+__","",z$old_group_id)
}
scenarios[,old_group_id:=NA_character_]
for(i in seq_len(nrow(scenarios))) {
 r<-scenarios[i]
 ts<-r$t_subset; hs<-r$s_subset
 if(r$selection_family=="B") {
   ts<-old_subset(r$outcome,r$stratum,"testo",ts);hs<-old_subset(r$outcome,r$stratum,"shbg",hs)
 }
 if(is.na(ts)||is.na(hs)) next
 v<-old_pairs[outcome==r$outcome & stratum==r$stratum & selection_family==r$selection_family & t_subset==ts & s_subset==hs]
 if(nrow(v)>1L) stop("Ambiguous baseline MVMR scenario")
 if(nrow(v)==1L) scenarios[i,old_group_id:=paste0("mvmr2_cluster__",v$scenario_id)]
}
scenarios[,group_id:=paste0("mvmr2_rediscovered__",scenario_id)]
scenarios[,primary_selection:=selection_family=="A" | !(grepl("^mixed__pre__B__.*shbg_S1_HP$",scenario_id)|grepl("^type1__peri__B__testo_T1_HP__",scenario_id))]
scenarios[,n_old:=vapply(old_group_id,function(g) if(is.na(g)) NA_integer_ else nrow(old_mv[group_id==g]),integer(1))]
scenarios[,same_final_IVs:=vapply(seq_len(.N),function(i) if(is.na(old_group_id[i])) NA else setequal(models[scenario_id==scenarios$scenario_id[i],SNP],old_mv[group_id==scenarios$old_group_id[i],SNP]),logical(1))]
# Use the full validated NO_BMI harmonised rows to keep the complete metadata.
inputs <- rbindlist(lapply(seq_len(nrow(scenarios)),function(i){
 r<-scenarios[i]; ids<-models[scenario_id==r$scenario_id,SNP]; d<-copy(mv2[outcome==r$outcome & stratum==r$stratum & keep==TRUE & SNP %in% ids]);stopifnot(setequal(d$SNP,ids));d[,parent_group_id:=group_id]; d[,group_id:=r$group_id];setorder(d,SNP);d
}))
stopifnot(!anyDuplicated(inputs[,.(outcome,group_id,action,SNP)]))
dir.create(run_dir,recursive=TRUE)
fwrite(subset_summary,file.path(run_dir,"dual_selection_cluster_level_counts.csv"))
fwrite(audit,file.path(run_dir,"dual_selection_source_to_master_audit.csv"))
fwrite(reconciliation,file.path(run_dir,"shared_source_mapping_reconciliation.csv"))
fwrite(scenarios,file.path(run_dir,"dual_selection_pair_feasibility.csv"))
fwrite(models,file.path(run_dir,"dual_selection_scenario_MVMR2_inputs_NOT_FOR_ESTIMATION.csv"))
fwrite(strength,file.path(run_dir,"dual_selection_conditional_F.csv"))
fwrite(failures,file.path(run_dir,"dual_selection_errors.csv"))
fwrite(inputs,file.path(run_dir,"MVMR_harmonised_all_actions.csv"))
fwrite(inputs[,.(n_kept=.N),by=.(outcome,group_id,action)],file.path(run_dir,"harmonisation_summary.csv"))
fwrite(data.table(file=clump_files,md5=unname(tools::md5sum(clump_files))),file.path(run_dir,"master_clump_checksums.csv"))
writeLines(capture.output(sessionInfo()),file.path(run_dir,"R_sessionInfo.txt"))
print(scenarios[,.(scenario_id,n_old,n_union_kept,same_final_IVs,n_removed_or_unavailable_source_rows)],nrows=Inf)
print(strength,nrows=Inf)
cat("Mapping errors:",nrow(failures),"\nSTOP: inspect mappings and strength before running Step 12.\n")
if(nrow(failures)) stop("Mapping/conditional F errors: review saved audit")
