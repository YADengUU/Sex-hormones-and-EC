#!/usr/bin/env Rscript
# Rebuild the original pre-exclusion MR-Clust inputs and run steps 07 to 09.
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if (length(args)<1L) stop("Usage: Rscript run_mrclust.R DATA_DIR [NEW_OUTPUT_DIR]")
release <- normalizePath(args[1], mustWork=TRUE)
out <- if (length(args)>1L) args[2] else "replay_mrclust"
if (file.exists(out)) stop("Use a new destination")
scripts <- normalizePath("NO_BMI_MR_workflow", mustWork=TRUE)
prepared <- file.path(out, "prepared", "full")
reference <- file.path(out, "mrclust_BMI_reference")
stopifnot(dir.create(prepared, recursive=TRUE),dir.create(reference))
read_tsv <- function(name) {
  path <- file.path(release,name)
  con <- if (endsWith(path,".gz")) gzfile(path,"rt") else file(path,"rt")
  on.exit(close(con))
  as.data.table(read.delim(con,quote="",stringsAsFactors=FALSE,na.strings="NA"))
}
for (fam in c("SVMR","MVMR")) {
  x <- read_tsv(paste0("NO_BMI/",fam,"_harmonised.tsv.gz"))
  missing <- read_tsv(paste0("support/",fam,"_rs630372_pre_exclusion.tsv"))
  missing[,exposure_model:="NO_BMI"]
  x <- rbindlist(list(x,missing),use.names=TRUE)
  x[,keep:=TRUE]
  stopifnot(!anyDuplicated(x[,.(outcome,group_id,SNP)]))
  fwrite(x,file.path(prepared,paste0(fam,"_harmonised_all_actions.csv")))
}
r <- read_tsv("support/MRClust_refit_keys.tsv.gz")
r[,stratum:=sub("^svmr_([^_]+)_.*","\\1",group_id)]
src <- read_tsv("support/candidate_refits_NO_BMI.tsv.gz")
setnames(src,"snp_id","raw_id")
audit <- merge(r,src,by=c("stratum","hormone","raw_id"))
stopifnot(nrow(audit)==806L)
audit[,`:=`(analysis_set="full_SVMR",action=2L,new_beta=sign*slope,new_se=se)]
fwrite(audit,file.path(out,"prepared","exposure_replacement_audit.csv"))
old <- merge(read_tsv("BMI_adjusted/SVMR_harmonised.tsv.gz"),
             read_tsv("support/MRClust_BMI_reference.tsv.gz"),by=c("outcome","group_id","SNP"))
stopifnot(nrow(old)==806L)
fwrite(old,file.path(reference,"assignments.csv"))
fwrite(read_tsv("support/MRClust_seeds.tsv"),file.path(reference,"seeds.csv"))
fwrite(read_tsv("support/MRClust_BMI_seed_stability.tsv"),file.path(reference,"mrclust_seed_SNP_stability.csv"))
run_discovery <- function() {
  wd <- setwd(out)
  on.exit(setwd(wd))
  for (filename in c("07_NO_BMI_MRClust_discovery.R","08_NO_BMI_MRClust_stability.R",
                     "09_NO_BMI_compare_cluster_membership_FIXED.R")) {
    sys.source(file.path(scripts,filename),envir=new.env(parent=globalenv()))
  }
}
run_discovery()
