#!/usr/bin/env Rscript
# No participant-level inputs required.
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) stop("Usage: Rscript run_from_harmonised.R DATA_DIR NO_BMI|BMI_adjusted|cluster [NEW_OUTPUT_DIR]")
data_dir <- normalizePath(args[1], mustWork = TRUE)
run <- match.arg(args[2], c("NO_BMI", "BMI_adjusted", "cluster"))
model <- if (run == "cluster") "NO_BMI" else run
destination <- if (length(args) >= 3L) args[3] else paste0("replay_",run)
if (file.exists(destination)) stop("Choose a fresh output directory")
engine <- normalizePath("NO_BMI_MR_workflow/NO_BMI_cluster_estimator.R", mustWork=TRUE)
read_table <- function(...) {
  con <- gzfile(file.path(data_dir,...),open="rt")
  on.exit(close(con))
  as.data.table(read.delim(con, quote="", stringsAsFactors=FALSE, na.strings="NA", check.names=FALSE))
}
if (run=="cluster") members <- read_table("support","cluster_instruments.tsv.gz")
load_set <- function(fam) {
  x <- read_table(model, paste0(fam, "_harmonised.tsv.gz"))
  stopifnot(all(x$exposure_model == model), all(x$action == 2L),
            !anyDuplicated(x[,.(outcome,group_id,SNP)]))
  if (run=="cluster") {
    m <- members[family==fam,.(outcome,group_id,parent_group_id,SNP)]
    setnames(x,"group_id","parent_group_id")
    x <- merge(m,x,by=c("outcome","parent_group_id","SNP"),sort=FALSE)
    stopifnot(nrow(x)==nrow(m))
    setorder(x,group_id,SNP)
  }
  x[,keep:=TRUE]
  x
}
sets <- lapply(c("SVMR","MVMR"),load_set)
counts <- rbindlist(lapply(sets,function(x) x[,.(n_kept=.N),by=.(outcome,group_id,action)]))
ref <- fread(file.path(data_dir,"coefficient_checks.tsv"))
scope_id <- if (run=="cluster") "cluster" else "full"
ref <- ref[exposure_model==model & scope==scope_id]
k <- c("outcome","group_id")
chk <- merge(counts,unique(ref[,.(outcome,group_id,n_instruments)]),by=k,all=TRUE)
expected_count <- if (run=="cluster") 34L else 38L
stopifnot(!anyNA(chk),all(chk$n_kept==chk$n_instruments),nrow(chk)==expected_count)
input <- file.path(destination,"inputs")
stopifnot(dir.create(input,recursive=TRUE))
for (i in 1:2) fwrite(sets[[i]],file.path(input,paste0(c("SVMR","MVMR")[i],"_harmonised_all_actions.csv")))
fwrite(counts,file.path(input,"harmonisation_summary.csv"))
e <- new.env(parent=globalenv())
e$followup_input <- normalizePath(input)
e$followup_output <- file.path(normalizePath(destination),"estimates")
e$followup_expected <- nrow(counts)
sys.source(engine,envir=e)
est <- fread(file.path(e$followup_output,"MR_results_combined_tidy.csv"))
join <- c("outcome","group_id","exposure","method")
got <- merge(ref,est[,.(outcome,group_id,exposure,method,beta,n_instruments_R=n_instruments)],by=join,all.x=TRUE)
stopifnot(nrow(got)==nrow(ref),all(is.finite(got$beta)),
          all(got$n_instruments_R == got$n_instruments),max(abs(got$beta-got$reported_beta))<1e-7)
fwrite(got,file.path(destination,"verified_coefficients.tsv"),sep="\t")
message("Verified ",nrow(got)," point estimates. Review estimates/method_errors.csv before interpretation.")
