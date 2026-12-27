# Compare rediscovered NO_BMI clusters with old fixed-membership NO_BMI and BMI runs.
# Membership changes are intentional here: do not require identical SNP counts.
suppressPackageStartupMessages(library(data.table))
root <- normalizePath(getwd(),mustWork=TRUE)
base <- file.path(root,"results","mrclust_no_bmi","followup")
out <- file.path(base,"comparison")
if(dir.exists(out)) stop("Archive existing Step 13 comparison directory before rerunning")
read <- function(...) fread(file.path(...))
svmeta <- read(base,"prepared_svmr","selection_summary.csv")
mvmeta <- read(base,"mapping","dual_selection_pair_feasibility.csv")
sv <- read(base,"svmr","MR_results_combined_tidy.csv")
mv <- read(base,"mvmr","MR_results_combined_tidy.csv")
old <- read(root,"results","cluster","MR_results_combined_tidy.csv")
old_bmi <- read(root,"baseline","cluster_baseline_estimates.csv")
# Keep each new cluster model as its own row, even when two new sensitivity
# models correspond to the same historical model.
meta <- rbindlist(list(svmeta[,.(outcome,stratum,group_id,old_group_id,primary_selection,model_family="SVMR",cluster_label,selection_role,exploratory_small_cluster,n_final=n_source,n_old,same_final_IVs)],mvmeta[,.(outcome,stratum,group_id,old_group_id,primary_selection,model_family="MVMR",selection_family,t_subset,s_subset,exploratory_small_cluster=t_source_below_4|s_source_below_4,n_final=n_union_kept,n_old,same_final_IVs)]),fill=TRUE)
stopifnot(nrow(meta)==34L,!anyDuplicated(meta[,.(outcome,group_id)]))
new <- rbindlist(list(sv,mv),fill=TRUE)
keys <- c("outcome","group_id","action","exposure","method")
stopifnot(!anyDuplicated(new[,..keys]),!anyDuplicated(old[,..keys]),!anyDuplicated(old_bmi[,..keys]))
# Both new and old results use the original successful method names.
z <- merge(new,meta,by=c("outcome","group_id","stratum"),all.x=TRUE,sort=FALSE)
stopifnot(nrow(z)==nrow(new),all(z$n_instruments==z$n_final))
attach_old <- function(d,b,suffix) {
  cols<-c("outcome","group_id","action","exposure","method","n_instruments","beta","se","pval","OR","OR_low","OR_high")
  b<-copy(b[,..cols]);setnames(b,"group_id","old_group_id")
  fields<-c("n_instruments","beta","se","pval","OR","OR_low","OR_high")
  setnames(b,fields,paste0(fields,suffix))
  merge(d,b,by=c("outcome","old_group_id","action","exposure","method"),all.x=TRUE,sort=FALSE,allow.cartesian=TRUE)
}
z<-attach_old(z,old,"_fixed_NO_BMI");z<-attach_old(z,old_bmi,"_fixed_BMI")
stopifnot(nrow(z)==nrow(new),all(z$n_old[!is.na(z$n_instruments_fixed_NO_BMI)]==z$n_instruments_fixed_NO_BMI[!is.na(z$n_instruments_fixed_NO_BMI)]))
z[,`:=`(delta_beta_vs_fixed_NO_BMI=beta-beta_fixed_NO_BMI,delta_beta_vs_fixed_BMI=beta-beta_fixed_BMI,comparison_status=ifelse(is.na(old_group_id),"new_configuration",ifelse(is.na(beta_fixed_NO_BMI),"old_method_unavailable","paired")))]
# Independently compute SVMR and MVMR IVW from the actual new prepared inputs.
svin<-read(base,"prepared_svmr","SVMR_harmonised_all_actions.csv");mvin<-read(base,"prepared_mvmr","MVMR_harmonised_all_actions.csv")
svcheck<-svin[,.(exposure=hormone[1],n_expected=.N,beta_expected=sum(exposure_beta*outcome_beta_aligned/outcome_se^2)/sum(exposure_beta^2/outcome_se^2)),by=.(outcome,group_id,action)]
mvcheck<-mvin[,{
 X<-cbind(beta_testo,beta_shbg);w<-1/outcome_se^2
 .(exposure=c("testo","shbg"),n_expected=.N,beta_expected=as.numeric(qr.solve(X*sqrt(w),outcome_beta_aligned*sqrt(w))))
},by=.(outcome,group_id,action)]
expected<-rbindlist(list(svcheck,mvcheck))
primary<-z[method %in% c("Inverse variance weighted","Wald ratio","MV-IVW_random")]
ids<-c("outcome","group_id","action","exposure")
stopifnot(nrow(primary)==52L,nrow(expected)==52L,!anyDuplicated(primary[,..ids]))
chk<-merge(expected,primary[,c(ids,"n_instruments","beta"),with=FALSE],by=ids,all=TRUE)
chk[,abs_difference:=abs(beta-beta_expected)]
stopifnot(nrow(chk)==52L,all(chk$n_expected==chk$n_instruments),all(chk$abs_difference<1e-7*pmax(1,abs(chk$beta_expected))))
# Point estimates must remain identical when the actual instrument sets do.
stopifnot(all(abs(primary[same_final_IVs==TRUE & comparison_status=="paired",delta_beta_vs_fixed_NO_BMI])<1e-7))
f<-read(base,"mvmr","MVMR_conditional_F.csv")
f<-merge(f,mvmeta[,.(outcome,group_id,old_group_id,selection_family,primary_selection)],by=c("outcome","group_id"),all.x=TRUE)
f0<-read(root,"results","cluster","MVMR_conditional_F.csv");setnames(f0,c("group_id","conditional_F","n_instruments"),c("old_group_id","F_fixed_NO_BMI","n_fixed_NO_BMI"))
fkeys<-c("outcome","old_group_id","action","exposure","covariance_assumption")
f<-merge(f,f0[,c(fkeys,"F_fixed_NO_BMI","n_fixed_NO_BMI"),with=FALSE],by=fkeys,all.x=TRUE,allow.cartesian=TRUE)
stopifnot(nrow(f)==72L)
f[,weak_F:=conditional_F<=10]
# Preserve diagnostics, including new models and any optional estimator errors.
dir.create(out,recursive=TRUE)
fwrite(z,file.path(out,"rediscovered_all_methods_comparison.csv"));fwrite(primary,file.path(out,"rediscovered_IVW_comparison.csv"));fwrite(chk,file.path(out,"rediscovered_IVW_independent_check.csv"));fwrite(f,file.path(out,"rediscovered_conditional_F_comparison.csv"));fwrite(meta,file.path(out,"final_instrument_counts.csv"))
for(stage in c("svmr","mvmr")) file.copy(file.path(base,stage,"method_errors.csv"),file.path(out,paste0(stage,"_method_errors.csv")))
print(primary[,.(outcome,stratum,group_id,exposure,n_old,n_final,same_final_IVs,OR_fixed_BMI,OR_fixed_NO_BMI,OR)],nrows=Inf)
cat("Comparison saved to",out,"\n")
