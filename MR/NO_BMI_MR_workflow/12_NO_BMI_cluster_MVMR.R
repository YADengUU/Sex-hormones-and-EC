# Run only after reviewing Step 11 mapping and conditional strength audit.
suppressPackageStartupMessages(library(data.table))
root <- normalizePath(getwd(),mustWork=TRUE)
base <- file.path(root,"results","mrclust_no_bmi","followup")
map <- file.path(base,"mapping")
prep <- file.path(base,"prepared_mvmr")
res <- file.path(base,"mvmr")
if(dir.exists(prep)||dir.exists(res)) stop("Archive existing Step 12 outputs before rerunning")
read_map <- function(x) fread(file.path(map,x))
meta <- read_map("dual_selection_pair_feasibility.csv")
f <- read_map("dual_selection_conditional_F.csv")
err <- read_map("dual_selection_errors.csv")
stopifnot(nrow(err)==0L,nrow(meta)==18L,nrow(f)==72L,!anyDuplicated(f[,.(scenario_id,covariance_assumption,exposure)]),all(is.finite(f$conditional_F)))
check <- read_map("master_clump_checksums.csv")
stopifnot(identical(as.character(unname(tools::md5sum(check$file))),as.character(check$md5)))
d <- read_map("MVMR_harmonised_all_actions.csv")
stopifnot(all(d$action==2L),all(toupper(as.character(d$keep))=="TRUE"),!anyDuplicated(d[,.(group_id,SNP)]))
# Check that prepared coefficients still equal the full action-2 NO_BMI data.
full <- fread(file.path(root,"prepared","full","MVMR_harmonised_all_actions.csv"))
full <- full[action==2L & analysis=="MVMR_two" & toupper(as.character(keep))=="TRUE"]
k <- function(x,g) paste(x$outcome,g,x$SNP,sep="|")
ix <- match(k(d,d$parent_group_id),k(full,full$group_id));stopifnot(!anyNA(ix))
for(nm in c("beta_testo","se_testo","beta_shbg","se_shbg","outcome_beta_aligned","outcome_se")) stopifnot(all(abs(d[[nm]]-full[[nm]][ix])<1e-12))
for(nm in c("reference_effect_allele","reference_other_allele")) stopifnot(identical(as.character(d[[nm]]),as.character(full[[nm]][ix])))
counts <- d[,.(n_kept=.N),by=.(outcome,group_id,action)]
stopifnot(nrow(counts)==nrow(meta),all(counts$n_kept==meta$n_union_kept[match(counts$group_id,meta$group_id)]))
# Weak configurations are retained for transparency and flagged, not removed.
weak <- f[conditional_F<=10]
if(nrow(weak)) {cat("EXPLORATORY / CONDITIONAL F <= 10 (not automatically excluded):\n");print(weak,nrows=Inf)}
sv <- fread(file.path(base,"prepared_svmr","SVMR_harmonised_all_actions.csv"))
dir.create(prep,recursive=TRUE)
fwrite(sv[0],file.path(prep,"SVMR_harmonised_all_actions.csv"));fwrite(d,file.path(prep,"MVMR_harmonised_all_actions.csv"));fwrite(counts,file.path(prep,"harmonisation_summary.csv"))
e <- new.env(parent=globalenv());e$followup_input<-prep;e$followup_output<-res;e$followup_expected<-nrow(meta)
sys.source("NO_BMI_cluster_estimator.R",envir=e)
# Cross-check conditional F against the separate mapping audit.
f2 <- fread(file.path(res,"MVMR_conditional_F.csv"));f[,group_id:=paste0("mvmr2_rediscovered__",scenario_id)]
kk <- c("outcome","group_id","exposure","covariance_assumption")
z <- merge(f[,c(kk,"conditional_F","n_instruments"),with=FALSE],f2[,c(kk,"conditional_F","n_instruments"),with=FALSE],by=kk,all=TRUE,suffixes=c("_audit","_estimation"))
z[,abs_difference:=abs(conditional_F_audit-conditional_F_estimation)]
fwrite(z,file.path(res,"conditional_F_reconciliation.csv"))
stopifnot(nrow(z)==72L,all(z$n_instruments_audit==z$n_instruments_estimation),all(z$abs_difference<1e-7*pmax(1,abs(z$conditional_F_audit))))
cat("Step 12 completed. Conditional F agrees with Step 11 audit.\n")
