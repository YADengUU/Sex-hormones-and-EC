# Run from the extracted NO_BMI_MR_workflow directory.
suppressPackageStartupMessages(library(data.table))
root <- normalizePath(getwd(), mustWork=TRUE)
baseline <- file.path(root,"baseline")
if (!file.exists(file.path(baseline,"SVMR_harmonised_all_actions.csv"))) stop("Set working directory to NO_BMI_MR_workflow")
read_base <- function(f) fread(file.path(baseline,f))
truth <- function(x) !is.na(x) & toupper(as.character(x)) == "TRUE"
normalise_id <- function(x) {
  x <- trimws(as.character(x))
  x <- sub("^X([0-9]+)\\.([0-9]+)_", "\\1:\\2_", x, ignore.case=TRUE)
  x <- sub("^(rs[0-9]+)_[0-9]+$", "\\1", x, ignore.case=TRUE)
  toupper(x)
}
lookup <- rbindlist(lapply(c("post","peri","pre","hrt"),function(st) {
  rbindlist(lapply(c("e","testo","shbg"),function(h) {
    suffix <- switch(h,e="estradiol_tobit.txt",testo="testo_tobit.txt",shbg="shbg_linear_from_testo_raw.txt")
    d <- fread(file.path(root,"regression_results",paste0(st,"_",suffix)))
    stopifnot(nrow(d)==400L, !anyDuplicated(d$snp_id), all(is.finite(d$slope)), all(is.finite(d$se)&d$se>0), all(is.finite(d$f_stat)), all(abs(d$f_stat-(d$slope/d$se)^2)<1e-7*pmax(1,d$f_stat)))
    if ("status" %in% names(d)) stopifnot(all(d$status=="ok"))
    stopifnot(all(grepl("_[ACGT]+$",d$snp_id,ignore.case=TRUE)))
    data.table(stratum=st,hormone=h,variant_key=normalise_id(sub("_[ACGT]+$","",d$snp_id,ignore.case=TRUE)),raw_id=d$snp_id,counted_allele=toupper(sub("^.*_","",d$snp_id)),slope=d$slope,se=d$se)
  }))
}))
stopifnot(nrow(lookup)==4800L,!anyDuplicated(lookup[,.(stratum,hormone,variant_key)]))
audit <- list()
replace_effects <- function(original,label) {
  d <- copy(original); d[,keep:=truth(keep)]
  sv <- "hormone" %in% names(d)
  for (h in c("e","testo","shbg")) {
    eligible <- if (sv) which(d$hormone==h) else if (h=="e") which(startsWith(d$group_id,"mvmr3_")) else seq_len(nrow(d))
    if (!length(eligible)) next
    bc <- if(sv) "exposure_beta" else paste0("beta_",h)
    sc <- if(sv) "exposure_se" else paste0("se_",h)
    # Excluded rows are never fitted; set exposure effects to NA to avoid mixing adjustments.
    dropped <- eligible[!d$keep[eligible]]
    if(length(dropped)) {set(d,i=dropped,j=bc,value=NA_real_);set(d,i=dropped,j=sc,value=NA_real_)}
    ix <- eligible[d$keep[eligible]]; if(!length(ix)) next
    v <- d[ix]; k <- paste(v$stratum,h,normalise_id(v$SNP),sep="|")
    j <- match(k,paste(lookup$stratum,lookup$hormone,lookup$variant_key,sep="|"))
    if(anyNA(j)) stop("Missing association: ",label," / ",paste(v$SNP[is.na(j)],collapse=", "))
    z <- lookup[j]; ea <- toupper(v$reference_effect_allele); oa <- toupper(v$reference_other_allele)
    if(anyNA(ea)|anyNA(oa)|any(ea==oa)|any(!(z$counted_allele==ea|z$counted_allele==oa))) stop("Incompatible counted allele in ",label," / ",h)
    sign <- ifelse(z$counted_allele==ea,1,-1); nb <- sign*z$slope
    audit[[length(audit)+1L]] <<- data.table(analysis_set=label,outcome=v$outcome,group_id=v$group_id,action=v$action,SNP=v$SNP,hormone=h,raw_id=z$raw_id,counted_allele=z$counted_allele,reference_effect_allele=ea,reference_other_allele=oa,sign=sign,old_beta=v[[bc]],old_se=v[[sc]],new_beta=nb,new_se=z$se,F=(nb/z$se)^2)
    set(d,i=ix,j=bc,value=nb);set(d,i=ix,j=sc,value=z$se)
  }
  invariant <- setdiff(names(original),c("keep","exposure_beta","exposure_se","beta_e","se_e","beta_testo","se_testo","beta_shbg","se_shbg"))
  stopifnot(identical(original[,..invariant],d[,..invariant]),identical(truth(original$keep),d$keep))
  d
}
full_sv <- replace_effects(read_base("SVMR_harmonised_all_actions.csv"),"full_SVMR")
full_mv <- replace_effects(read_base("MVMR_harmonised_all_actions.csv"),"full_MVMR")
cluster_sv <- replace_effects(read_base("fixed_cluster_SVMR.csv"),"cluster_SVMR")
cluster_mv <- replace_effects(read_base("fixed_cluster_MVMR.csv"),"cluster_MVMR")
a <- rbindlist(audit); ref <- fread(file.path(root,"independent_replacement_audit.csv"))
k <- c("analysis_set","outcome","group_id","action","SNP","hormone")
stopifnot(!anyDuplicated(a[,..k]),!anyDuplicated(ref[,..k]))
ck <- merge(a,ref,by=k,all=TRUE,suffixes=c("_R","_independent"))
stopifnot(nrow(ck)==14930L,nrow(a)==nrow(ref),all(ck$raw_id_R==ck$raw_id_independent),all(ck$sign_R==ck$sign_independent),all(abs(ck$new_beta_R-ck$new_beta_independent)<1e-12),all(abs(ck$new_se_R-ck$new_se_independent)<1e-12))
counts <- function(s,m) rbindlist(lapply(list(s,m),function(x) x[,.(n_kept=sum(keep)),by=.(outcome,group_id,action)]))
full_hsum <- read_base("harmonisation_summary.csv")
cc <- merge(full_hsum,counts(full_sv,full_mv),by=c("outcome","group_id","action"),all=TRUE,suffixes=c("_old","_new"))
stopifnot(nrow(cc)==114L,all(cc$n_kept_old==cc$n_kept_new),nrow(cluster_sv)==173L,nrow(cluster_mv)==546L)
out <- file.path(root,"prepared")
if(dir.exists(out)) stop("prepared already exists; archive or rename it before repeating Step 01")
for (x in c("full","cluster")) dir.create(file.path(out,x),recursive=TRUE)
write_set <- function(s,m,hsum,folder) {
  fwrite(s,file.path(folder,"SVMR_harmonised_all_actions.csv"));fwrite(m,file.path(folder,"MVMR_harmonised_all_actions.csv"));fwrite(hsum,file.path(folder,"harmonisation_summary.csv"))
}
write_set(full_sv,full_mv,full_hsum,file.path(out,"full"))
write_set(cluster_sv,cluster_mv,counts(cluster_sv,cluster_mv),file.path(out,"cluster"))
fwrite(a,file.path(out,"exposure_replacement_audit.csv"))
fwrite(a[,.(n=.N,n_F_below_10=sum(F<10),min_F=min(F),median_F=median(F)),by=.(analysis_set,outcome,group_id,action,hormone)],file.path(out,"marginal_F_summary.csv"))
fwrite(a[analysis_set=="full_SVMR" & action==2 & F<10],file.path(out,"weak_full_SVMR_IVs.csv"))
cat("Preparation complete: ",nrow(a)," retained SNP-exposure rows; allele flips: ",sum(a$sign==-1),"\n",sep="")
print(a[,.(n=.N),by=analysis_set]); print(a[analysis_set=="full_SVMR" & action==2 & F<10,.(outcome,group_id,SNP,F)])
