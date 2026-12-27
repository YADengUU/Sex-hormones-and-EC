# Compare discovery solutions, not numeric cluster labels. No MR is refitted.
suppressPackageStartupMessages(library(data.table))
root <- normalizePath(getwd(), mustWork=TRUE)
ref_dir <- file.path(root,"mrclust_BMI_reference")
base_dir <- file.path(root,"results","mrclust_no_bmi")
disc <- file.path(base_dir,"discovery")
stab <- file.path(base_dir,"stability")
out <- file.path(base_dir,"comparison")
if (dir.exists(out)) stop("Archive existing comparison directory before rerunning")
read_assign <- function(path) {
  x <- fread(path,colClasses=c(cluster_class="character"))
  x[, model := paste(outcome,stratum,hormone,sep="__")]
  x[, substantive := !tolower(cluster_class) %in% c("null","junk")]
  x[, hp := probability >= 0.80]
  stopifnot(nrow(x)==806L, !anyDuplicated(x[,.(model,SNP)]),all(is.finite(x$probability)),all(x$probability>=0 & x$probability<=1))
  x
}
a <- read_assign(file.path(ref_dir,"assignments.csv"))
b <- read_assign(file.path(disc,"mrclust_all_SNP_assignments.csv"))
stopifnot(nrow(fread(file.path(disc,"mrclust_fit_errors.csv")))==0L)
setorder(a,model,SNP);setorder(b,model,SNP)
stopifnot(identical(a[,.(model,SNP)],b[,.(model,SNP)]))
for(nm in c("outcome_beta_aligned","outcome_se")) stopifnot(all(abs(a[[nm]]-b[[nm]])<1e-12))
for(nm in c("reference_effect_allele","reference_other_allele")) stopifnot(identical(a[[nm]],b[[nm]]))
# Optional seed comparison: if stability has been completed, require all runs.
has_stability <- file.exists(file.path(stab,"mrclust_seed_SNP_stability.csv"))
if(has_stability) {
  stopifnot(nrow(fread(file.path(stab,"mrclust_seed_fit_errors.csv")))==0L,
            nrow(fread(file.path(stab,"mrclust_seed_fit_summary.csv")))==132L)
  old_seed <- fread(file.path(ref_dir,"mrclust_seed_SNP_stability.csv"),colClasses=c(original_cluster="character"))
  new_seed <- fread(file.path(stab,"mrclust_seed_SNP_stability.csv"),colClasses=c(original_cluster="character"))
}
get_sets <- function(x) split(as.character(x$SNP),as.character(x$cluster_class))
jac <- function(x,y) {u<-union(x,y);if(!length(u)) return(NA_real_);length(intersect(x,y))/length(u)}
get_core <- function(seedtab,mod,cl) seedtab[model==mod & original_cluster==cl & n_successful_seeds==10 & fraction_in_corresponding_cluster==1,SNP]
pairs <- list(); transitions <- list(); summaries <- list()
for(mod in unique(a$model)) {
  x <- a[model==mod]; y <- b[model==mod]
  xa <- get_sets(x[substantive == TRUE]); ya <- get_sets(y[substantive == TRUE])
  xh <- get_sets(x[substantive == TRUE & hp == TRUE]); yh <- get_sets(y[substantive == TRUE & hp == TRUE])
  summaries[[mod]] <- data.table(model=mod,n_IV=nrow(x),n_substantive_BMI=length(xa),n_substantive_NO_BMI=length(ya),n_HP_clusters_BMI=length(xh),n_HP_clusters_NO_BMI=length(yh),n_qualifying_BMI=sum(lengths(xh)>=4),n_qualifying_NO_BMI=sum(lengths(yh)>=4),n_null_BMI=sum(tolower(x$cluster_class)=="null"),n_null_NO_BMI=sum(tolower(y$cluster_class)=="null"),n_junk_BMI=sum(tolower(x$cluster_class)=="junk"),n_junk_NO_BMI=sum(tolower(y$cluster_class)=="junk"))
  transitions[[mod]] <- data.table(model=mod,SNP=x$SNP,cluster_BMI=x$cluster_class,cluster_NO_BMI=y$cluster_class,posterior_BMI=x$probability,posterior_NO_BMI=y$probability,highprob_BMI=x$hp,highprob_NO_BMI=y$hp,substantive_BMI=x$substantive,substantive_NO_BMI=y$substantive,mean_BMI=x$cluster_mean,mean_NO_BMI=y$cluster_mean,bx_BMI=x$exposure_beta,bx_NO_BMI=y$exposure_beta,se_BMI=x$exposure_se,se_NO_BMI=y$exposure_se,F_BMI=(x$exposure_beta/x$exposure_se)^2,F_NO_BMI=(y$exposure_beta/y$exposure_se)^2)
  # Include unmatched old or new substantive components as explicit zero-overlap rows.
  grid <- CJ(old_class=if(length(xa)) names(xa) else NA_character_,new_class=if(length(ya)) names(ya) else NA_character_,unique=TRUE)
  if(!length(xa)&&!length(ya)) next
  for(i in seq_len(nrow(grid))) {
    oc <- grid$old_class[i]; nc <- grid$new_class[i]
    X <- if(is.na(oc)) character() else xa[[oc]]; Y <- if(is.na(nc)) character() else ya[[nc]]
    H <- if(is.na(oc)) character() else xh[[oc]]; I <- if(is.na(nc)) character() else yh[[nc]]
    m0 <- if(is.na(oc)) NA_real_ else x[cluster_class==oc,cluster_mean][1]
    m1 <- if(is.na(nc)) NA_real_ else y[cluster_class==nc,cluster_mean][1]
    C0 <- if(has_stability&&!is.na(oc)) get_core(old_seed,mod,oc) else character()
    C1 <- if(has_stability&&!is.na(nc)) get_core(new_seed,mod,nc) else character()
    pairs[[length(pairs)+1L]] <- data.table(model=mod,cluster_BMI=oc,cluster_NO_BMI=nc,mean_BMI=m0,mean_NO_BMI=m1,abs_mean_change=abs(m1-m0),same_mean_direction=sign(m0)==sign(m1),n_assigned_BMI=length(X),n_assigned_NO_BMI=length(Y),n_shared_assigned=length(intersect(X,Y)),J_assigned=jac(X,Y),n_HP_BMI=length(H),n_HP_NO_BMI=length(I),n_shared_HP=length(intersect(H,I)),J_HP=jac(H,I),qualifies_BMI=length(H)>=4L,qualifies_NO_BMI=length(I)>=4L,identical_assigned=setequal(X,Y),identical_HP=setequal(H,I),lost_HP=paste(sort(setdiff(H,I)),collapse=";"),gained_HP=paste(sort(setdiff(I,H)),collapse=";"),n_seed_core_BMI=if(has_stability) length(C0) else NA_integer_,n_seed_core_NO_BMI=if(has_stability) length(C1) else NA_integer_,J_seed_core=if(has_stability) jac(C0,C1) else NA_real_)
  }
}
p <- rbindlist(pairs); t <- rbindlist(transitions); s <- rbindlist(summaries)
# Rank each original cluster against the new clusters by assigned-member Jaccard,
# then HP overlap and fitted mean proximity. Reciprocal matching is a diagnostic,
# not a forced one-to-one mapping. Inspect all pairs for splits/merges.
p[, hp_rank := fifelse(is.na(J_HP),-1,J_HP)]
p[, slope_rank := fifelse(is.na(abs_mean_change),Inf,abs_mean_change)]
setorder(p,model,cluster_BMI,-J_assigned,-hp_rank,slope_rank,cluster_NO_BMI)
p[, best_for_BMI := seq_len(.N)==1L & !is.na(cluster_BMI) & !is.na(cluster_NO_BMI) & J_assigned>0,by=.(model,cluster_BMI)]
setorder(p,model,cluster_NO_BMI,-J_assigned,-hp_rank,slope_rank,cluster_BMI)
p[, best_for_NO_BMI := seq_len(.N)==1L & !is.na(cluster_BMI) & !is.na(cluster_NO_BMI) & J_assigned>0,by=.(model,cluster_NO_BMI)]
p[, reciprocal_best := best_for_BMI & best_for_NO_BMI]
p[,c("hp_rank","slope_rank"):=NULL]
# Explicit unmatched components: includes clusters with no overlapping assigned SNPs.
unmatched_old <- p[!is.na(cluster_BMI),.(has_match=any(best_for_BMI)),by=.(model,cluster_BMI)][has_match==FALSE]
unmatched_new <- p[!is.na(cluster_NO_BMI),.(has_match=any(best_for_NO_BMI)),by=.(model,cluster_NO_BMI)][has_match==FALSE]
dir.create(out,recursive=TRUE)
fwrite(s,file.path(out,"model_cluster_counts.csv"))
fwrite(p,file.path(out,"all_substantive_cluster_pairs.csv"))
fwrite(p[best_for_BMI|best_for_NO_BMI],file.path(out,"cluster_membership_comparison.csv"))
fwrite(unmatched_old,file.path(out,"unmatched_BMI_clusters.csv"));fwrite(unmatched_new,file.path(out,"unmatched_NO_BMI_clusters.csv"))
fwrite(t,file.path(out,"SNP_membership_transitions.csv"))
fwrite(t[,.N,by=.(model,cluster_BMI,cluster_NO_BMI)],file.path(out,"cluster_transition_counts.csv"))
fwrite(t[F_NO_BMI<10],file.path(out,"weak_instruments_retained.csv"))
if(has_stability) {
  old_s <- fread(file.path(ref_dir,"mrclust_seed_stability_summary.csv"),colClasses=c(original_cluster="character"))
  new_s <- fread(file.path(stab,"mrclust_seed_stability_summary.csv"),colClasses=c(original_cluster="character"))
  old_s[, specification:="BMI"]; new_s[, specification:="NO_BMI"]
  fwrite(rbindlist(list(old_s,new_s),fill=TRUE),file.path(out,"seed_stability_both_specifications.csv"))
}
print(s,nrows=Inf)
print(p[best_for_BMI|best_for_NO_BMI,.(model,cluster_BMI,cluster_NO_BMI,mean_BMI,mean_NO_BMI,n_assigned_BMI,n_assigned_NO_BMI,J_assigned,n_HP_BMI,n_HP_NO_BMI,J_HP,reciprocal_best)],nrows=Inf)
cat("Results:",out,"\nSeed stability included:",has_stability,"\n")
