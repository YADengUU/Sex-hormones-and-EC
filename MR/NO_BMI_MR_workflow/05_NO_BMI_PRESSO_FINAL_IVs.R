
# A fresh run normally has one matching folder. Set the named environment
# variable to pin an exact directory when several versions exist.
study_dir <- function(parent, prefix, variable) {
  path <- Sys.getenv(variable, "")
  if (!nzchar(path)) {
    dirs <- list.dirs(parent, recursive = FALSE, full.names = TRUE)
    path <- dirs[startsWith(basename(dirs), prefix)]
    if (length(path) != 1L) stop("Set ", variable, " to the verified input directory.")
  }
  normalizePath(path, mustWork = TRUE)
}

# =============================================================================
# STEP 05 FINAL: MR-PRESSO ON BMI-UNADJUSTED FINAL FULL INSTRUMENT SETS
# =============================================================================
# Includes: eligible SVMR; the six primary non-HRT two-exposure MVMR models;
#           two exploratory HRT three-exposure MVMR models.
# Optional non-HRT three-exposure models are not primary and disabled.
# No outlier is removed from the primary MR models by this script.
# MR-PRESSO is a sensitivity method, and estimates after outlier correction
# are conditional on an outcome-informed procedure.
# Uses Step 15 exclusions for postmenopausal SHBG SVMR and T+SHBG MVMR.
# Original sources are read-only; output is a new timestamped directory.
# =============================================================================

root <- normalizePath(getwd(), mustWork = TRUE)
set.seed(314159265L)
harmonisation_dir <- file.path(root,"prepared","full")  # Optional pin to a specific CleanMR_harmonise_... dir
estimation_dir <- file.path(root,"results","full")     # Optional pin to a specific CleanMR_estimates_... dir
step15_dir <- study_dir(file.path(root, "results", "weak_IV_sensitivity"), "20", "EC_STEP15")
# Set TRUE to check the full run plan and stop before any simulations.
PREFLIGHT_ONLY <- FALSE
MODE <- "final"            # "pilot" = peri/HRT only; "final" = all four strata
N_DISTRIBUTIONS_PILOT <- 10000L
N_DISTRIBUTIONS_FINAL <- 20000L
OUTLIER_TEST <- TRUE
DISTORTION_TEST <- TRUE
ALLOW_GLOBAL_ONLY_FALLBACK <- TRUE # Logged explicitly if full test fails
INCLUDE_NONHRT_3_EXPOSURE <- FALSE  # Weak estradiol conditional F; exploratory only
ALPHA <- 0.05

suppressPackageStartupMessages(library(data.table))
if (!requireNamespace("MRPRESSO", quietly=TRUE)) {
  stop("MRPRESSO is not installed. See Step 08B README for installation instructions.")
}
stopifnot(MODE %in% c("pilot", "final"), ALPHA > 0, ALPHA < 1)
ndist <- if (MODE=="pilot") N_DISTRIBUTIONS_PILOT else N_DISTRIBUTIONS_FINAL

latest_dir <- function(prefix, required) {
  opts <- list.dirs(root, recursive=FALSE, full.names=TRUE)
  opts <- opts[startsWith(basename(opts), prefix)]
  opts <- opts[vapply(opts, function(z) all(file.exists(file.path(z, required))), logical(1))]
  if (!length(opts)) stop("No complete ",prefix," folder under ",root)
  opts[which.max(file.info(opts)$mtime)]
}
if (is.null(harmonisation_dir)) harmonisation_dir <- latest_dir(
  "CleanMR_harmonise_", c("SVMR_harmonised_all_actions.csv", "MVMR_harmonised_all_actions.csv"))
if (is.null(estimation_dir)) estimation_dir <- latest_dir(
  "CleanMR_estimates_", c("SVMR_results_all_methods.csv", "MVMR_results_all_methods.csv"))
cat("\nHarmonisation directory: ", harmonisation_dir,
    "\nEstimation directory: ", estimation_dir,"\n",sep="")
sv_file <- file.path(harmonisation_dir,"SVMR_harmonised_all_actions.csv")
mv_file <- file.path(harmonisation_dir,"MVMR_harmonised_all_actions.csv")
sv_fit_file <- file.path(estimation_dir,"SVMR_results_all_methods.csv")
mv_fit_file <- file.path(estimation_dir,"MVMR_results_all_methods.csv")
sv <- fread(sv_file); mv <- fread(mv_file)
sv_fit <- fread(sv_fit_file); mv_fit <- fread(mv_fit_file)
truth <- function(z) !is.na(z) & toupper(as.character(z))=="TRUE"
sv[, keep:=truth(keep)]; mv[,keep:=truth(keep)]
if (anyDuplicated(sv[,.(outcome,group_id,action,SNP)]) ||
    anyDuplicated(mv[,.(outcome,group_id,action,SNP)])) {
  stop("Duplicate SNP in a harmonised outcome/group/action; investigate")
}
for (f in c("outcome","group_id","stratum","action","SNP","keep",
            "outcome_beta_aligned","outcome_se")) {
  if (!f %in% names(sv) || !f %in% names(mv)) stop("Required column missing: ",f)
}
if (!all(c("exposure_beta","exposure_se","hormone") %in% names(sv))) stop("Bad SVMR input")
if (!all(c("beta_testo","se_testo","beta_shbg","se_shbg","beta_e","se_e") %in% names(mv))) stop("Bad MVMR input")
if (!setequal(unique(sv$action), 1:3) || !setequal(unique(mv$action),1:3)) stop("Expected actions 1-3")

# Use exactly the Step 15 prepared inputs and coefficient estimates for the
# four affected eligible models. Secondary non-HRT MVMR3 is not tested.
# Validate against the original prepared inputs before replacing anything.
target <- "rs630372"
stopifnot(MODE=="final", !INCLUDE_NONHRT_3_EXPOSURE)
read_required <- function(p) {
  if (!file.exists(p) || file.info(p)$size == 0) stop("Missing/empty input: ",p)
  fread(p, showProgress=FALSE)
}
step15_sv_file <- file.path(step15_dir,"prepared","SVMR_harmonised_all_actions.csv")
step15_mv_file <- file.path(step15_dir,"prepared","MVMR_harmonised_all_actions.csv")
step15_sf_file <- file.path(step15_dir,"estimates","SVMR_results_all_methods.csv")
step15_mf_file <- file.path(step15_dir,"estimates","MVMR_results_all_methods.csv")
step15_scan_file <- file.path(step15_dir,"15_model_membership_scan.csv")
step15_check_file <- file.path(step15_dir,"15_IVW_independent_check.csv")
step15_errors_file <- file.path(step15_dir,"estimates","method_errors.csv")
stopifnot(nrow(read_required(step15_errors_file))==0L)
scan <- read_required(step15_scan_file)
stopifnot(nrow(scan[n_target>0])==6L, all(scan[n_target>0,scope]=="full"))
ind15 <- read_required(step15_check_file)
stopifnot(nrow(ind15)==12L, all(is.finite(ind15$abs_diff_excluded)),
          all(ind15$abs_diff_excluded<1e-7))
sv15 <- read_required(step15_sv_file); mv15 <- read_required(step15_mv_file)
sf15 <- read_required(step15_sf_file); mf15 <- read_required(step15_mf_file)
sv15[,keep:=truth(keep)]; mv15[,keep:=truth(keep)]
# Check that the exclusion is identical to dropping one specified row;
# compare every retained input column shared by the original and Step 15.
key_model <- function(d) paste(d$outcome,d$group_id,d$action,sep="\034")
near <- function(a,b,tol=1e-12) {
  if(length(a)!=length(b)) return(FALSE)
  if(is.numeric(a)&&is.numeric(b)) {
    if(!identical(is.na(a),is.na(b))) return(FALSE)
    z<-!is.na(a)
    return(all(is.finite(a[z])&is.finite(b[z])) && all(abs(a[z]-b[z])<=tol*pmax(1,abs(a[z]),abs(b[z]))))
  }
  identical(as.character(a),as.character(b))
}
replace_models <- function(old,new,oldfit,newfit,gid0,old_n,new_n) {
  audit <- list()
  for (j in seq_along(old_n)) {
    oc0 <- c("mixed","type1")[j]
    before <- old[outcome==oc0 & group_id==gid0 & action==2L & keep==TRUE]
    after <- new[outcome==oc0 & group_id==gid0 & action==2L & keep==TRUE]
    stopifnot(nrow(before)==old_n[j],nrow(after)==new_n[j],
              sum(tolower(before$SNP)==target)==1L,
              !any(tolower(after$SNP)==target),!anyDuplicated(after$SNP))
    expected <- before[tolower(SNP)!=target]
    stopifnot(setequal(expected$SNP,after$SNP))
    after <- after[match(expected$SNP,after$SNP)]
    stopifnot(all(names(expected)%in%names(after)))
    for (nm in names(expected)) {
      if(!near(expected[[nm]],after[[nm]])) stop("Step 15 input mismatch: ",oc0,"/",gid0,"/",nm)
    }
    # Replace the entire action-2 model, not just a single coefficient.
    # Keep actions 1/3 intact; they will not be used by MR-PRESSO.
    cols <- names(old)
    after <- after[,..cols]
    old <- rbindlist(list(old[!(outcome==oc0 & group_id==gid0 & action==2L)],after),use.names=TRUE)
    f <- newfit[outcome==oc0 & group_id==gid0 & action==2L]
    stopifnot(nrow(f)>0L, all(f$n_instruments==new_n[j]))
    oldfit <- rbindlist(list(oldfit[!(outcome==oc0 & group_id==gid0 & action==2L)],f),use.names=TRUE,fill=TRUE)
    audit[[j]] <- data.table(outcome=oc0,group_id=gid0,n_original=old_n[j],n_final=new_n[j],excluded_SNP=target)
  }
  list(inputs=old,estimates=oldfit,audit=rbindlist(audit))
}
sr <- replace_models(sv,sv15,sv_fit,sf15,"svmr_post_shbg",c(172L,175L),c(171L,174L))
mr <- replace_models(mv,mv15,mv_fit,mf15,"mvmr2_post",c(278L,282L),c(277L,281L))
sv <- sr$inputs; sv_fit <- sr$estimates; mv <- mr$inputs; mv_fit <- mr$estimates
replacement_audit <- rbindlist(list(sr$audit,mr$audit))
print(replacement_audit)
cat("Step 15 sources: ",step15_dir,"\n",sep="")
out_dir <- file.path(root, paste0("CleanMR_PRESSO_08B_FINAL_IVs_", MODE,"_",format(Sys.time(),"%Y%m%d_%H%M%S")))
if (dir.exists(out_dir)) stop("Refusing to overwrite an existing directory")
dir.create(out_dir, recursive=TRUE)
cat("Results directory: ",out_dir,"\n",sep="")

specs <- rbindlist(list(
  unique(sv[action==2L,.(family="SVMR",outcome,group_id,stratum,hormone)]),
  unique(mv[action==2L & (startsWith(group_id,"mvmr2_") |
                    group_id=="mvmr3_hrt" |
                    (INCLUDE_NONHRT_3_EXPOSURE & startsWith(group_id,"mvmr3_"))),
            .(family="MVMR",outcome,group_id,stratum,hormone=NA_character_)])),fill=TRUE)
if (MODE=="pilot") specs<-specs[stratum %in% c("peri","hrt")]
setorder(specs, family, outcome, stratum, group_id)
if (!nrow(specs)) stop("No models selected for this scope")
# All models are checked before the first simulation. The 9 size-ineligible
# SVMR models remain in the status output (not silently dropped).
preflight <- vector("list",nrow(specs))
for (i in seq_len(nrow(specs))) {
  sp<-specs[i]; oc<-sp$outcome; gid<-sp$group_id; fam<-sp$family
  v<-if(fam=="SVMR") sv[outcome==oc & group_id==gid & action==2L & keep==TRUE]
     else mv[outcome==oc & group_id==gid & action==2L & keep==TRUE]
  ex<-if(fam=="SVMR") unique(v$hormone) else if(gid=="mvmr3_hrt") c("testo","shbg","e") else c("testo","shbg")
  bx<-if(fam=="SVMR") "exposure_beta" else paste0("beta_",ex)
  sx<-if(fam=="SVMR") "exposure_se" else paste0("se_",ex)
  n<-nrow(v); k<-length(bx); eligible<-n>k+2L
  stopifnot(n>0L,!anyDuplicated(v$SNP),!any(tolower(v$SNP)==target),
            n<ndist,n/ndist<=ALPHA)
  if(eligible) {
    cc<-c(bx,sx,"outcome_beta_aligned","outcome_se")
    stopifnot(all(cc%in%names(v)),all(is.finite(as.matrix(v[,..cc]))),
              all(as.matrix(v[,..sx])>0),all(v$outcome_se>0))
    X<-as.matrix(v[,..bx]);w<-1/v$outcome_se^2
    stopifnot(qr(X*sqrt(w))$rank==k)
    beta<-as.numeric(qr.solve(X*sqrt(w),v$outcome_beta_aligned*sqrt(w)))
    base<-if(fam=="SVMR") sv_fit[outcome==oc & group_id==gid & action==2L & method_id=="mr_ivw"]
          else mv_fit[outcome==oc & group_id==gid & action==2L & method=="MV-IVW_random"]
    stopifnot(nrow(base)==k,all(base$n_instruments==n),setequal(base$exposure,ex))
    base<-base[match(ex,exposure)]
    diff<-max(abs(beta-base$beta));stopifnot(is.finite(diff),diff<1e-7)
  } else diff<-NA_real_
  preflight[[i]]<-data.table(family=fam,outcome=oc,group_id=gid,n_SNPs=n,k_exposures=k,
      eligible=eligible,input_source=if(gid%in%c("svmr_post_shbg","mvmr2_post")) "Step15" else "Step02",
      max_abs_IVW_difference=diff)
}
plan<-rbindlist(preflight)
stopifnot(nrow(plan)==32L,sum(plan$eligible)==23L,sum(plan$input_source=="Step15")==4L,
          sum(plan[eligible==TRUE,k_exposures])==33L)
fwrite(plan,file.path(out_dir,"05_FINAL_IVs_preflight.csv"))
fwrite(replacement_audit,file.path(out_dir,"05_FINAL_IVs_replacement_audit.csv"))
inputs<-c(sv_file,mv_file,sv_fit_file,mv_fit_file,step15_sv_file,step15_mv_file,
          step15_sf_file,step15_mf_file,step15_scan_file,step15_check_file,step15_errors_file)
fwrite(data.table(path=inputs,md5=unname(tools::md5sum(inputs))),file.path(out_dir,"05_FINAL_IVs_input_manifest.csv"))
print(plan)
cat("Preflight passed: 23 eligible, 9 size-ineligible models; 4 updated models.\n")
if (PREFLIGHT_ONLY) {
  cat("PREFLIGHT_ONLY=TRUE: no simulations performed.\n")
} else {


fits <- list(); tests <- list(); outlier_rows<-list(); checks<-list()
statuses<-list(); errors<-list()
log_error<-function(oc,gid,what,detail) {
  errors[[length(errors)+1L]] <<- data.table(outcome=oc,group_id=gid,
                    phase=what,detail=as.character(detail))
}
fmtval <- function(z) if (length(z) && !is.null(z)) paste(as.character(z),collapse=";") else NA_character_
nonzero <- function(x) is.finite(x) & x>0

checkpoint <- function(completed) {
  # A recoverable snapshot of all completed models, including skips/errors.
  dest<-file.path(out_dir,"05_FINAL_IVs_checkpoint.rds")
  tmp<-paste0(dest,".tmp")
  saveRDS(list(completed=completed,fits=fits,tests=tests,outlier_rows=outlier_rows,
               checks=checks,statuses=statuses,errors=errors),tmp)
  if(!file.rename(tmp,dest)) stop("Could not save checkpoint: ",dest)
}
for (i in seq_len(nrow(specs))) {
  if(i>1L) checkpoint(i-1L)
  spec<-specs[i]
  oc<-as.character(spec$outcome); gid<-as.character(spec$group_id)
  family<-as.character(spec$family); stratum<-as.character(spec$stratum)
  v<-if (family=="SVMR") sv[outcome==oc & group_id==gid & action==2L & keep==TRUE]
     else mv[outcome==oc & group_id==gid & action==2L & keep==TRUE]
  setorder(v,SNP)
  n<-nrow(v)
  ex<-if (family=="SVMR") "exposure" else if (gid=="mvmr3_hrt" || startsWith(gid,"mvmr3_"))
       c("testo","shbg","e") else c("testo","shbg")
  bxcols<-if (family=="SVMR") "exposure_beta" else paste0("beta_",ex)
  sxcols<-if (family=="SVMR") "exposure_se" else paste0("se_",ex)
  kval<-length(bxcols)
  reason<-NA_character_; stat<-"skipped"
  if (n <= kval+2L) reason<-paste0("MR-PRESSO requires n > k+2; n=",n,", k=",kval)
  if (is.na(reason) && n>=ndist) reason<-"n must be smaller than NbDistribution"
  if (is.na(reason) && n/ndist > ALPHA)
    reason<-"Outlier multiplicity resolution n/NbDistribution exceeds alpha; increase simulation count"
  if (is.na(reason) && anyNA(v[, c(bxcols,sxcols,"outcome_beta_aligned","outcome_se"),with=FALSE]))
    reason<-"Missing effect or SE"
  if (is.na(reason) && any(!is.finite(as.matrix(v[,c(bxcols,sxcols,"outcome_beta_aligned","outcome_se"),with=FALSE]))))
    reason<-"Nonfinite effect or SE"
  if (is.na(reason) && (any(as.matrix(v[,sxcols,with=FALSE])<=0) || any(v$outcome_se<=0)))
    reason<-"Nonpositive SE"
  if (is.na(reason) && qr(as.matrix(v[,bxcols,with=FALSE]))$rank < kval)
    reason<-"Exposure association matrix not full rank"
  if (!is.na(reason)) {
    statuses[[length(statuses)+1L]]<-data.table(family=family,outcome=oc,
       group_id=gid,stratum=stratum,n_SNPs=n,k_exposures=kval,
       status="skipped",detail=reason,nb_distributions=ndist)
    cat("SKIP ",oc,"/",gid,": ",reason,"\n",sep="")
    next
  }
  # MR-PRESSO must receive an ordinary data.frame; rownames become the SNP IDs.
  dat<-data.frame(v[,c(bxcols,sxcols,"outcome_beta_aligned","outcome_se"),with=FALSE],
                  check.names=FALSE)
  names(dat)<-c(bxcols,sxcols,"outcome_beta_aligned","outcome_se")
  rownames(dat)<-as.character(v$SNP)
  # Package explicitly reorients all effects to the FIRST exposure sign.
  # This is a simultaneous per-SNP sign flip of X and Y, so a no-intercept
  # weighted regression coefficient must be unchanged.
  seed<-as.integer(20261115L+sum(utf8ToInt(paste(oc,gid,sep="_"))))
  warn_env<-new.env(parent=emptyenv()); warn_env$msg<-character()
  run_fit<-function(outlier,distortion) {
    withCallingHandlers(
      MRPRESSO::mr_presso(BetaOutcome="outcome_beta_aligned",
       BetaExposure=bxcols, SdOutcome="outcome_se", SdExposure=sxcols,
       OUTLIERtest=outlier, DISTORTIONtest=distortion,
       data=dat, NbDistribution=as.integer(ndist), SignifThreshold=ALPHA,seed=seed),
      warning=function(w) {
        warn_env$msg<-c(warn_env$msg,conditionMessage(w))
        invokeRestart("muffleWarning")
      })
  }
  cat(format(Sys.time(),"%Y-%m-%d %H:%M:%S")," START ",i,"/",nrow(specs)," ",oc,"/",gid," (n=",n,")\n",sep="");flush.console()
  fit<-tryCatch(run_fit(OUTLIER_TEST,DISTORTION_TEST),error=function(e) {
    log_error(oc,gid,"MR-PRESSO full",conditionMessage(e)); NULL
  })
  stat<-"ok"
  if (is.null(fit) && ALLOW_GLOBAL_ONLY_FALLBACK) {
    fit<-tryCatch(run_fit(FALSE,FALSE),error=function(e) {
      log_error(oc,gid,"MR-PRESSO global-only fallback",conditionMessage(e)); NULL
    })
    if (!is.null(fit)) stat<-"global_only_fallback"
  }
  if (is.null(fit)) {
    statuses[[length(statuses)+1L]]<-data.table(family=family,outcome=oc,
      group_id=gid,stratum=stratum,n_SNPs=n,k_exposures=kval,
      status="failed",detail=paste(warn_env$msg,collapse=" | "),nb_distributions=ndist)
    next
  }
  mr<-fit[["Main MR results"]]
  if (!is.data.frame(mr) || !all(c("Exposure","MR Analysis","Causal Estimate","Sd","P-value") %in% names(mr)))
    stop("Unexpected MR-PRESSO Main MR results shape for: ",oc,"/",gid)
  mr<-as.data.table(mr)
  mr[, `:=`(family=family,outcome=oc,group_id=gid,stratum=stratum,
            n_SNPs=n,k_exposures=kval,nb_distributions=ndist,status=stat)]
  setnames(mr,c("Exposure","MR Analysis","Causal Estimate","Sd","T-stat","P-value"),
           c("exposure_id","PRESSO_analysis","beta","se","t_stat","pval"),skip_absent=TRUE)
  mr[, `:=`(OR=exp(beta),OR_low=exp(beta-1.96*se),OR_high=exp(beta+1.96*se))]
  fits[[length(fits)+1L]]<-mr

  # Reject gross coefficient disagreements: raw PRESSO must equal the direct
  # harmonised IVW weighted-regression beta, not necessarily its model SE.
  raw<-mr[PRESSO_analysis=="Raw"]
  if (nrow(raw)!=kval || !setequal(raw$exposure_id,bxcols))
    stop("MR-PRESSO did not return exactly k raw effects: ",oc,"/",gid)
  raw<-raw[match(bxcols,exposure_id)]
  bX<-as.matrix(v[,bxcols,with=FALSE]); y<-v$outcome_beta_aligned
  w<-1/v$outcome_se^2
  b_ind<-as.vector(solve(crossprod(bX,sweep(bX,1,w,`*`)),crossprod(bX,w*y)))
  check_delta<-abs(raw$beta-b_ind)
  checks[[length(checks)+1L]]<-data.table(
    family=family,outcome=oc,group_id=gid,exposure_id=bxcols,
    PRESSO_raw_beta=raw$beta,independent_beta=b_ind,abs_difference=check_delta)
  if (any(!is.finite(check_delta)) || max(check_delta)>1e-7)
    stop("MR-PRESSO raw estimate differs from independent IVW: ",oc,"/",gid)
  base<-if(family=="SVMR") {
     sv_fit[outcome==oc & group_id==gid & action==2L & method_id=="mr_ivw"]
    } else {
     mv_fit[outcome==oc & group_id==gid & action==2L & method=="MV-IVW_random"]
    }
  if (nrow(base)!=kval) stop("Incorrect/missing saved Step 3 IVW baseline for ",oc,"/",gid)
  if (family=="MVMR") base<-base[match(ex,exposure)]
  if (any(!is.finite(base$beta)) || any(base$n_instruments!=n) || max(abs(raw$beta-base$beta))>1e-7) stop("MR-PRESSO raw estimate differs from Step 3: ",oc,"/",gid)

  p_res<-fit[["MR-PRESSO results"]]
  global<-p_res[["Global Test"]]
  out_test<-p_res[["Outlier Test"]]
  distortion<-p_res[["Distortion Test"]]
  tests[[length(tests)+1L]]<-data.table(
    family=family,outcome=oc,group_id=gid,stratum=stratum,
    n_SNPs=n,k_exposures=kval,nb_distributions=ndist,
    global_RSS=if(length(global$RSSobs)) as.numeric(global$RSSobs) else NA_real_,
    global_Pvalue_reported=fmtval(global$Pvalue),
    n_outliers_reported=if(is.data.frame(out_test)) sum(!is.na(out_test$Pvalue) &
       (suppressWarnings(as.numeric(out_test$Pvalue))<=ALPHA |
        grepl("^<",as.character(out_test$Pvalue)))) else 0L,
    distortion_coefficient_reported=fmtval(distortion[["Distortion Coefficient"]]),
    distortion_Pvalue_reported=fmtval(distortion[["Pvalue"]]),
    status=stat,package_warnings=fmtval(warn_env$msg))
  if (is.data.frame(out_test) && nrow(out_test)) {
    oo<-as.data.table(out_test, keep.rownames="SNP")
    oo[, `:=`(family=family,outcome=oc,group_id=gid,stratum=stratum,
              n_SNPs=n,nb_distributions=ndist)]
    outlier_rows[[length(outlier_rows)+1L]]<-oo
  }
  statuses[[length(statuses)+1L]]<-data.table(family=family,outcome=oc,
    group_id=gid,stratum=stratum,n_SNPs=n,k_exposures=kval,
    status=stat,detail=fmtval(warn_env$msg),nb_distributions=ndist)
  cat("OK ",oc,"/",gid," (n=",n,", k=",kval,", Ndist=",ndist,")\n",sep="")
}

checkpoint(nrow(specs))
bind<-function(z,proto) if(length(z)) rbindlist(z,fill=TRUE) else as.data.table(proto)
fwrite(bind(fits,data.table(family=character(),outcome=character(),group_id=character())),
       file.path(out_dir,"08B_PRESSO_main_estimates.csv"))
fwrite(bind(tests,data.table(family=character(),outcome=character(),group_id=character())),
       file.path(out_dir,"08B_PRESSO_global_distortion.csv"))
fwrite(bind(outlier_rows,data.table(SNP=character(),outcome=character(),group_id=character())),
       file.path(out_dir,"08B_PRESSO_outlier_per_SNP.csv"))
fwrite(bind(checks,data.table(family=character(),outcome=character(),group_id=character())),
       file.path(out_dir,"08B_PRESSO_raw_IVW_validation.csv"))
fwrite(bind(statuses,data.table(family=character(),outcome=character(),group_id=character())),
       file.path(out_dir,"08B_PRESSO_model_status.csv"))
fwrite(bind(errors,data.table(outcome=character(),group_id=character(),phase=character(),detail=character())),
       file.path(out_dir,"08B_PRESSO_method_errors.csv"))
fwrite(data.table(source=c("mode","nb_distributions","include_nonHRT_3_exposure",
                          "harmonisation_dir","estimation_dir","sv_harmonised_md5",
                          "mv_harmonised_md5","sv_results_md5","mv_results_md5","MRPRESSO_version","step15_dir","primary_IV_policy"),
 value=c(MODE,as.character(ndist),as.character(INCLUDE_NONHRT_3_EXPOSURE),
         harmonisation_dir,estimation_dir,
         unname(tools::md5sum(sv_file)),unname(tools::md5sum(mv_file)),
         unname(tools::md5sum(sv_fit_file)),unname(tools::md5sum(mv_fit_file)),
         as.character(utils::packageVersion("MRPRESSO")),step15_dir,"rs630372 excluded from four eligible postmenopausal models")),
       file.path(out_dir,"08B_run_settings.csv"))
writeLines(capture.output(sessionInfo()),file.path(out_dir,"R_sessionInfo.txt"))
status_table<-bind(statuses,data.table(family=character(),outcome=character(),group_id=character()))
print(status_table[,.(N=.N),by=status])
writeLines(c("MR-PRESSO confidence intervals in 08B_PRESSO_main_estimates.csv are provisional normal-based intervals, retained for compatibility with the original Step 5 output.",
             "Step 16 must reconstruct and validate t-based raw and outlier-corrected intervals using actual retained counts. Do not use provisional intervals in final figures.",
             "Distortion results retained as raw package outputs; multivariable distortion p-values are not approved for inferential reporting."),
           file.path(out_dir,"REPORTING_NOTE.txt"))
stopifnot(nrow(status_table)==32L)
if(sum(status_table$status=="ok")!=23L || sum(status_table$status=="skipped")!=9L || length(errors)) {
  warning("Run returned nonstandard model status or errors. Outputs saved; inspect model status and method errors before reporting.")
} else {
  stopifnot(sum(vapply(checks,nrow,integer(1)))==33L)
  cat("All 23 eligible models completed; 33 raw coefficients validated; 9 size-ineligible models skipped.\n")
}
cat("\nStep 05 FINAL IVs outputs: ",out_dir,"\n",sep="")
} # end simulation branch
