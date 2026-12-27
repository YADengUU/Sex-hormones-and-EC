# Compare completed full/cluster runs with the original BMI-adjusted estimates.
suppressPackageStartupMessages(library(data.table))
root <- normalizePath(getwd(),mustWork=TRUE)
base <- file.path(root,"baseline"); results <- file.path(root,"results")
expected <- fread(file.path(root,"independent_IVW_expected.csv"))
key <- c("outcome","group_id","action","exposure","method")
columns <- c(key,"stratum","n_instruments","beta","se","pval","OR","OR_low","OR_high")
compare <- function(old,new) {
  stopifnot(!anyDuplicated(old[,..key]),!anyDuplicated(new[,..key]))
  z <- merge(old[,..columns],new[,..columns],by=key,all=TRUE,suffixes=c("_BMI","_NO_BMI"))
  z[, comparison_status:=fifelse(is.na(beta_BMI),"new_only",fifelse(is.na(beta_NO_BMI),"baseline_only","paired"))]
  z[, `:=`(delta_beta=beta_NO_BMI-beta_BMI,OR_ratio=OR_NO_BMI/OR_BMI)]
  if(any(z[comparison_status=="paired",n_instruments_BMI!=n_instruments_NO_BMI])) stop("Instrument count mismatch")
  z
}
verify <- function(new,scope) {
  e <- expected[startsWith(analysis_set,paste0(scope,"_"))]
  iv <- new[method %in% c("Wald ratio","Inverse variance weighted","MV-IVW_random")]
  ids <- c("outcome","group_id","action","exposure")
  stopifnot(!anyDuplicated(iv[,..ids]))
  z <- merge(e,iv[,c(ids,"n_instruments","beta"),with=FALSE],by=ids,all=TRUE,suffixes=c("_expected","_R"))
  stopifnot(nrow(z)==nrow(e),all(z$n_instruments_expected==z$n_instruments_R),all(abs(z$beta-z$beta_expected)<1e-7))
  z[,abs_beta_difference:=abs(beta-beta_expected)];z
}
full_file <- file.path(results,"full","MR_results_combined_tidy.csv")
if(!file.exists(full_file)) stop("Run 02 first")
old <- fread(file.path(base,"MR_results_combined_tidy.csv")); new <- fread(full_file)
checks <- verify(new,"full")
# Include optional 08A MV-median results if exactly one completed run is present.
median_dirs <- list.dirs(root,recursive=FALSE,full.names=TRUE)
median_dirs <- median_dirs[startsWith(basename(median_dirs),"CleanMR_sensitivity_08A_final_") & file.exists(file.path(median_dirs,"08A_MVMR_Lasso_and_Median.csv"))]
if(length(median_dirs)>1L) stop("Multiple completed 08A runs: archive older runs outside this workflow folder")
if(length(median_dirs)==1L) {
  add_median <- function(d) {
    d <- d[method=="MV-Median"]
    if(!nrow(d)) return(d)
    stopifnot(all(d$bootstrap_iterations==10000L))
    d[,`:=`(method="MV-Median_bootstrap10000",action=2L,n_instruments=n_SNPs)]
    d[,..columns]
  }
  old <- rbindlist(list(old,add_median(fread(file.path(base,"08A_MVMR_Lasso_and_Median(1).csv")))),fill=TRUE)
  new <- rbindlist(list(new,add_median(fread(file.path(median_dirs,"08A_MVMR_Lasso_and_Median.csv")))),fill=TRUE)
}
full <- compare(old,new)
# 24 primary SVMR models + six two-exposure and two HRT three-exposure MVMR models.
primary <- full[action==2L & method %in% c("Wald ratio","Inverse variance weighted","MV-IVW_random") & (startsWith(group_id,"svmr_")|startsWith(group_id,"mvmr2_")|group_id=="mvmr3_hrt")]
stopifnot(nrow(primary)==42L,all(primary$comparison_status=="paired"))
output <- file.path(results,"comparisons",format(Sys.time(),"%Y%m%d_%H%M%S"));dir.create(output,recursive=TRUE)
fwrite(full,file.path(output,"full_all_methods_paired.csv"));fwrite(primary,file.path(output,"full_primary_action2_paired.csv"));fwrite(checks,file.path(output,"full_IVW_independent_check.csv"))
strength <- function(old,new,keys) {
  merge(old[,c(keys,"conditional_F"),with=FALSE],new[,c(keys,"conditional_F"),with=FALSE],by=keys,all=TRUE,suffixes=c("_BMI","_NO_BMI"))
}
fk <- c("outcome","group_id","action","exposure","covariance_assumption")
fwrite(strength(fread(file.path(base,"MVMR_conditional_F.csv")),fread(file.path(results,"full","MVMR_conditional_F.csv")),fk),file.path(output,"full_conditional_F_paired.csv"))
cluster_file <- file.path(results,"cluster","MR_results_combined_tidy.csv")
if(file.exists(cluster_file)) {
  cn <- fread(cluster_file); co <- fread(file.path(base,"cluster_baseline_estimates.csv")); cl <- compare(co,cn)
  fwrite(verify(cn,"cluster"),file.path(output,"cluster_IVW_independent_check.csv"));fwrite(cl,file.path(output,"cluster_all_methods_paired.csv"))
  cf <- fread(file.path(base,"dual_selection_conditional_F.csv"));cf[,`:=`(group_id=paste0("mvmr2_cluster__",scenario_id),action=2L)]
  fwrite(strength(cf,fread(file.path(results,"cluster","MVMR_conditional_F.csv")),fk),file.path(output,"cluster_conditional_F_paired.csv"))
}
cat("Comparison outputs: ",output,"\n",sep="")
print(primary[,.(outcome,group_id,exposure,n_instruments_NO_BMI,OR_BMI,OR_NO_BMI,delta_beta)],nrows=Inf)
