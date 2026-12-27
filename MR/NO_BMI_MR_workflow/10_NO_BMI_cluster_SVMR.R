# New clusters, action 2, with old cluster labels retained solely for reporting.
suppressPackageStartupMessages(library(data.table))
root <- normalizePath(getwd(),mustWork=TRUE)
base <- file.path(root,"results","mrclust_no_bmi")
full <- file.path(root,"prepared","full")
prep <- file.path(base,"followup","prepared_svmr")
res <- file.path(base,"followup","svmr")
if(dir.exists(prep)||dir.exists(res)) stop("Archive existing Step 10 outputs before rerunning")
rd <- function(p,...) fread(p,...)
truth <- function(x) !is.na(x)&toupper(as.character(x))=="TRUE"
a <- rd(file.path(base,"discovery","mrclust_all_SNP_assignments.csv"),colClasses=c(cluster_class="character"))
a[,model:=paste(outcome,stratum,hormone,sep="__")]
m <- rd(file.path(base,"comparison","cluster_membership_comparison.csv"),colClasses=c(cluster_BMI="character",cluster_NO_BMI="character"))
m <- m[truth(reciprocal_best)]
stopifnot(nrow(m)==14L, !anyDuplicated(m[,.(model,cluster_NO_BMI)]), !anyDuplicated(m[,.(model,cluster_BMI)]),all(truth(m$same_mean_direction)))
stopifnot(nrow(a)==806L,!anyDuplicated(a[,.(model,SNP)]),all(a$action==2L))
ss <- rd(file.path(base,"stability","mrclust_seed_SNP_stability.csv"),colClasses=c(original_cluster="character"))
stopifnot(nrow(rd(file.path(base,"stability","mrclust_seed_fit_errors.csv")))==0L,all(ss$n_successful_seeds==10L))
stopifnot(nrow(rd(file.path(base,"discovery","mrclust_fit_errors.csv")))==0L)
sv <- rd(file.path(full,"SVMR_harmonised_all_actions.csv"))
mv <- rd(file.path(full,"MVMR_harmonised_all_actions.csv"))
sv <- sv[action==2L & truth(keep) & stratum %in% c("post","peri","pre") & hormone %in% c("testo","shbg")]
sv[,model:=paste(outcome,stratum,hormone,sep="__")]
stopifnot(nrow(sv)==806L,!anyDuplicated(sv[,.(model,SNP)]))
setorder(sv,model,SNP);setorder(a,model,SNP)
stopifnot(identical(sv[,.(model,SNP)],a[,.(model,SNP)]))
for(nm in c("exposure_beta","exposure_se","outcome_beta_aligned","outcome_se")) stopifnot(all(abs(sv[[nm]]-a[[nm]])<1e-12))
for(nm in c("reference_effect_allele","reference_other_allele")) stopifnot(identical(as.character(sv[[nm]]),as.character(a[[nm]])))
# Canonical IDs derive from reciprocal Step 9 matches, not numeric NO_BMI labels.
sub <- merge(a[truth(is_substantive)],m[,.(model,cluster_NO_BMI,cluster_BMI)],by.x=c("model","cluster_class"),by.y=c("model","cluster_NO_BMI"),all.x=TRUE,sort=FALSE)
stopifnot(!anyNA(sub$cluster_BMI),uniqueN(sub[,.(model,cluster_BMI)])==14L)
sub[,cluster_label:=paste0(ifelse(hormone=="testo","T","S"),cluster_BMI)]
# Role names independent of counts. 14 main (13 qualifying + exploratory 2), two extra HP fits.
sel <- list(); allsets <- list(); meta <- list()
for(i in seq_len(nrow(m))) {
  r <- m[i]; mod <- r$model; cl <- r$cluster_NO_BMI; oldcl <- r$cluster_BMI
  z <- sub[model==mod & cluster_class==cl]
  h <- z[probability>=0.80]
  core <- ss[model==mod & original_cluster==cl & fraction_in_corresponding_cluster==1,SNP]
  stopifnot(nrow(z)==r$n_assigned_NO_BMI,nrow(h)==r$n_HP_NO_BMI,setequal(ss[model==mod & original_cluster==cl,SNP],h$SNP),all(core %in% h$SNP))
  lab <- unique(z$cluster_label); stopifnot(length(lab)==1L)
  allsets[[i]] <- z[,.(outcome,stratum,hormone,model,cluster_label,cluster_class,cluster_BMI,SNP,probability)]
  stable_case <- mod %in% c("mixed__pre__shbg","type1__peri__testo")
  small <- nrow(h)<4L
  stopifnot(!small || (mod=="mixed__peri__testo" && lab=="T2" && nrow(h)==2L))
  roles <- if(stable_case) c("core","HP") else if(small) "exploratory" else "HP"
  for(role in roles) {
    q <- if(role=="core") h[SNP %in% core] else h
    primary <- !(stable_case && role=="HP")
    gid <- paste("svmr_rediscovered",mod,lab,role,sep="__")
    sel[[length(sel)+1L]] <- q[,.(outcome,stratum,hormone,model,cluster_label,cluster_class,cluster_BMI,SNP,probability,group_id=gid,selection_role=role,primary_selection=primary,exploratory_small_cluster=small)]
    meta[[length(meta)+1L]] <- data.table(outcome=z$outcome[1],stratum=z$stratum[1],hormone=z$hormone[1],model=mod,cluster_label=lab,cluster_class=cl,cluster_BMI=oldcl,group_id=gid,selection_role=role,primary_selection=primary,exploratory_small_cluster=small,n_source=nrow(q))
  }
}
selected <- rbindlist(sel); membership <- rbindlist(allsets); metadata <- rbindlist(meta)
stopifnot(nrow(metadata)==16L,sum(metadata$primary_selection)==14L, !anyDuplicated(selected[,.(group_id,SNP)]))
# Select associations from validated NO_BMI full SVMR, not discovery summary means.
inputs <- rbindlist(lapply(seq_len(nrow(metadata)),function(i){
 r <- metadata[i]; ids <- selected[group_id==r$group_id,SNP]; d <- copy(sv[model==r$model & SNP %in% ids]); stopifnot(setequal(d$SNP,ids)); d[,parent_group_id:=group_id]; d[,group_id:=r$group_id]; setorder(d,SNP); d
}))
# Old group mapping by cluster role, using exact original baseline group names.
old <- rd(file.path(root,"baseline","fixed_cluster_SVMR.csv"))
old_ids <- unique(old[,.(model,group_id)])
old_assign <- rd(file.path(root,"mrclust_BMI_reference","assignments.csv"),colClasses=c(cluster_class="character"))
old_assign[,model:=paste(outcome,stratum,hormone,sep="__")]
metadata[,old_group_id:=NA_character_]
for(i in seq_len(nrow(metadata))){
 r<-metadata[i]; candidates<-old_ids[model==r$model,group_id]; oldmembers<-old_assign[model==r$model & cluster_class==r$cluster_BMI,SNP]
 candidates<-candidates[vapply(candidates,function(g) all(old[group_id==g,SNP] %in% oldmembers),logical(1))]
 if(r$model=="type1__peri__testo") candidates<-candidates[grepl(if(r$selection_role=="core") "stable_core" else "original",candidates)]
 if(length(candidates)>1L) stop("Ambiguous baseline SVMR correspondence: ",r$group_id)
 if(length(candidates)==1L) metadata[i,old_group_id:=candidates]
}
# For mixed pre SHBG the old 7-SNP model is reference for both new selections.
metadata[,n_old:=vapply(old_group_id,function(g) if(is.na(g)) NA_integer_ else nrow(old[group_id==g]),integer(1))]
metadata[,same_final_IVs:=vapply(seq_len(.N),function(i) if(is.na(old_group_id[i])) NA else setequal(selected[group_id==metadata$group_id[i],SNP],old[group_id==metadata$old_group_id[i],SNP]),logical(1))]
dir.create(prep,recursive=TRUE)
fwrite(selected,file.path(prep,"selected_SNPs.csv"));fwrite(membership,file.path(prep,"all_assigned_SNPs.csv"));fwrite(metadata,file.path(prep,"selection_summary.csv"))
fwrite(inputs,file.path(prep,"SVMR_harmonised_all_actions.csv"));fwrite(mv[0],file.path(prep,"MVMR_harmonised_all_actions.csv"))
fwrite(inputs[,.(n_kept=.N),by=.(outcome,group_id,action)],file.path(prep,"harmonisation_summary.csv"))
print(metadata,nrows=Inf)
# Reuse the previously successful estimator, isolated environment avoids variable collisions.
e <- new.env(parent=globalenv());e$followup_input<-prep;e$followup_output<-res;e$followup_expected<-nrow(metadata)
sys.source("NO_BMI_cluster_estimator.R",envir=e)
cat("Step 10 completed. Inspect selection_summary.csv and method_errors.csv.\n")
