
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

# Step 15: action-2 targeted deletion of rs630372; descriptive association audit.
# Run from NO_BMI_MR_workflow. Reuses the Step 10/12 estimator without modifying it.
# No clumping, harmonisation, cluster rediscovery, or primary-output overwriting.
local({
  suppressPackageStartupMessages(library(data.table))
  root <- normalizePath(getwd(), mustWork=TRUE)
  report_dir <- study_dir(file.path(root, "results", "final_MR_reporting"), "20", "EC_STEP14")
  target <- 'rs630372'
  relative_change_threshold <- 0.50 # descriptive flag only, not a selection rule
  res <- file.path(root,'results')
  follow <- file.path(res,'mrclust_no_bmi','followup')
  out <- file.path(res,'weak_IV_sensitivity',format(Sys.time(),'%Y%m%d_%H%M%S'))
  if(dir.exists(out)) stop('Refusing to overwrite: ',out)
  dir.create(out,recursive=TRUE)
  files_used <- character()
  read <- function(...) {
    f <- file.path(...)
    if(!file.exists(f)||file.info(f)$size==0) stop('Missing/empty input: ',f)
    files_used <<- unique(c(files_used,normalizePath(f)))
    fread(f,na.strings=c('NA',''),showProgress=FALSE)
  }
  write <- function(d,n) fwrite(d,file.path(out,n),na='NA')
  truth <- function(x) !is.na(x)&toupper(as.character(x))=='TRUE'
  near <- function(x,y,tol=1e-10) length(x)==length(y)&&all(is.finite(x)&is.finite(y))&&all(abs(x-y)<=tol*pmax(1,abs(x),abs(y)))
  kmodel <- c('scope','outcome','group_id','action')
  kcoef <- c(kmodel,'exposure','method')
  kF <- c(kmodel,'exposure','covariance_assumption')
  key <- function(d,k) {
    stopifnot(all(k %in% names(d)),!anyNA(d[,..k]))
    do.call(paste,c(as.list(d[,..k]),sep='\034'))
  }
  match_unique <- function(a,b,k,complete=FALSE) {
    ka<-key(a,k);kb<-key(b,k)
    stopifnot(!anyDuplicated(ka),!anyDuplicated(kb))
    j<-match(ka,kb);stopifnot(!anyNA(j),!complete||length(ka)==length(kb));j
  }
  # Step 14 supplies corrected CIs and the original coefficient baseline.
  validated <- read(report_dir,'14_all_MR_estimates_validated.csv')
  baseline <- validated[BMI_adjustment=='NO_BMI' & action==2L]
  stopifnot(nrow(validated)==1830L,!anyDuplicated(key(baseline,kcoef)))
  # Actual prepared action-2 retained inputs, including newly rediscovered clusters.
  locations <- list(
    full=c(file.path(root,'prepared','full'),file.path(root,'prepared','full')),
    fixed_cluster=c(file.path(root,'prepared','cluster'),file.path(root,'prepared','cluster')),
    rediscovered_cluster=c(file.path(follow,'prepared_svmr'),file.path(follow,'prepared_mvmr')))
  svs<-list();mvs<-list();scan<-list()
  for(s in names(locations)) {
    for(family in c('SVMR','MVMR')) {
      dir<-locations[[s]][if(family=='SVMR')1L else 2L]
      d<-read(dir,paste0(family,'_harmonised_all_actions.csv'))
      d<-d[action==2L & truth(keep)]
      d[,scope:=s]
      stopifnot(!anyDuplicated(key(d,c(kmodel,'SNP'))))
      # Check all available model counts against Step 14 (not just affected ones).
      counts<-d[,.(n_original=.N,n_target=sum(tolower(SNP)==tolower(target))),by=kmodel]
      counts[,family:=family]
      bc<-unique(baseline[,c(kmodel,'n_instruments'),with=FALSE])
      stopifnot(!anyDuplicated(key(bc,kmodel)))
      j<-match_unique(counts,bc,kmodel)
      stopifnot(all(counts$n_original==bc$n_instruments[j]),all(counts$n_target %in% 0:1))
      counts[,n_after_exclusion:=n_original-n_target]
      scan[[length(scan)+1L]]<-counts
      if(family=='SVMR') svs[[s]]<-d else mvs[[s]]<-d
    }
  }
  all_counts<-rbindlist(scan,use.names=TRUE)
  stopifnot(nrow(all_counts)==101L,!anyDuplicated(key(all_counts,kmodel))) # 38 full + 29 fixed + 34 rediscovered
  # Model scan is also an audit of the unchanged models. Never discard a model silently.
  write(all_counts,'15_model_membership_scan.csv')
  affected<-all_counts[n_target==1L]
  stopifnot(nrow(affected[scope=='full'])==6L,nrow(affected[scope=='fixed_cluster'])==0L)
  print(affected)
  # Audit marginal association changes at original selected SVMR instruments.
  # These are the actual retained full action-2 SNP-hormone records, not all GWAS hits.
  a<-read(root,'independent_replacement_audit.csv')
  a<-a[analysis_set=='full_SVMR' & action==2L]
  b0<-read(root,'baseline','SVMR_harmonised_all_actions.csv')
  b0<-b0[action==2L & truth(keep)]
  sf<-svs[['full']]
  kk<-c('outcome','group_id','action','SNP')
  j<-match_unique(sf,a,kk,TRUE);h<-match_unique(sf,b0,kk,TRUE)
  stopifnot(near(sf$exposure_beta,a$new_beta[j],1e-12),near(sf$exposure_se,a$new_se[j],1e-12),
    near(b0$exposure_beta[h],a$old_beta[j],1e-12),near(b0$exposure_se[h],a$old_se[j],1e-12),
    all(sf$hormone==a$hormone[j]),all(sf$reference_effect_allele==a$reference_effect_allele[j]),
    all(sf$reference_other_allele==a$reference_other_allele[j]))
  audit<-sf[,.(outcome,group_id,stratum,hormone,SNP,reference_effect_allele,reference_other_allele)]
  audit[,`:=`(beta_BMI=a$old_beta[j],se_BMI=a$old_se[j],beta_NO_BMI=a$new_beta[j],se_NO_BMI=a$new_se[j])]
  audit[,`:=`(F_BMI=(beta_BMI/se_BMI)^2,F_NO_BMI=(beta_NO_BMI/se_NO_BMI)^2,
    relative_abs_beta_change=ifelse(beta_BMI==0,NA_real_,abs(beta_NO_BMI-beta_BMI)/abs(beta_BMI)),
    sign_reversal=beta_BMI*beta_NO_BMI<0)]
  audit[,`:=`(crosses_below_10=F_BMI>10 & F_NO_BMI<=10,
    substantial_change=!is.na(relative_abs_beta_change)&relative_abs_beta_change>=relative_change_threshold,
    weak_NO_BMI=F_NO_BMI<=10)]
  write(audit,'15_SVMR_marginal_audit_by_outcome.csv')
  # Deduplicate identical exposure associations across the two outcome datasets.
  acols<-setdiff(names(audit),c('outcome','group_id'))
  au<-unique(audit[,..acols]);stopifnot(!anyDuplicated(au[,.(stratum,hormone,SNP)]))
  write(au,'15_SVMR_marginal_audit_unique.csv')
  flags<-au[weak_NO_BMI|crosses_below_10|substantial_change|sign_reversal]
  write(flags,'15_SVMR_marginal_flags.csv');print(flags)
  cat('Full retained SVMR records: ',nrow(audit),'; unique SNP-stratum-hormone associations: ',nrow(au),'\n',sep='')
  # Select only affected model inputs, remove exactly one SNP per model, and
  # retain original row order and effect-allele orientation for the estimator.
  sv_all<-rbindlist(svs,fill=TRUE,use.names=TRUE)
  mv_all<-rbindlist(mvs,fill=TRUE,use.names=TRUE)
  take<-function(d) d[key(d,kmodel) %in% key(affected,kmodel)]
  sv_before<-take(sv_all);mv_before<-take(mv_all)
  before<-rbindlist(list(sv_before,mv_before),fill=TRUE,use.names=TRUE)
  write(before[tolower(SNP)==tolower(target)],'15_excluded_SNP_associations.csv')
  sv_after<-sv_before[tolower(SNP)!=tolower(target)]
  mv_after<-mv_before[tolower(SNP)!=tolower(target)]
  counts<-rbindlist(list(sv_after[,.(n_kept=.N),by=kmodel],mv_after[,.(n_kept=.N),by=kmodel]))
  ix<-match_unique(counts,affected,kmodel,TRUE)
  stopifnot(all(counts$n_kept==affected$n_after_exclusion[ix]))
  # Estimator keys do not include scope. Verify no collisions before passing inputs.
  stopifnot(!anyDuplicated(counts[,.(outcome,group_id,action)]))
  prep<-file.path(out,'prepared');fit_dir<-file.path(out,'estimates');dir.create(prep)
  fwrite(sv_after,file.path(prep,'SVMR_harmonised_all_actions.csv'))
  fwrite(mv_after,file.path(prep,'MVMR_harmonised_all_actions.csv'))
  fwrite(counts[,.(outcome,group_id,action,n_kept)],file.path(prep,'harmonisation_summary.csv'))
  estimator<-file.path(root,'NO_BMI_cluster_estimator.R')
  stopifnot(file.exists(estimator));files_used<-unique(c(files_used,normalizePath(estimator)))
  e<-new.env(parent=globalenv());e$followup_input<-prep;e$followup_output<-fit_dir;e$followup_expected<-nrow(counts)
  sys.source(estimator,envir=e)
  errors<-read(fit_dir,'method_errors.csv');if(nrow(errors)) {print(errors);stop('Estimation errors: inspect ',fit_dir)}
  d<-read(fit_dir,'MR_results_combined_tidy.csv')
  km0<-setdiff(kmodel,'scope')
  d[,scope:=counts$scope[match(key(d,km0),key(counts,km0))]]
  stopifnot(!anyNA(d$scope),!anyDuplicated(key(d,kcoef)),all(d$n_instruments==counts$n_kept[match(key(d,kmodel),key(counts,kmodel))]))
  # Same inference convention validated in Step 14. Exact qnorm for new normal CIs.
  eg<-d$method=='MR Egger';stat<-abs(d$beta/d$se)
  p<-2*pnorm(-stat);p[eg]<-2*pt(-stat[eg],df=d$n_instruments[eg]-2L)
  stopifnot(all(is.finite(d$beta)),all(is.finite(d$se)&d$se>0),all(is.finite(d$pval)),
    all(abs(p-d$pval)<=1e-10),all(abs(p-d$pval)<=1e-7*pmax(p,d$pval,1e-280)))
  crit<-rep(qnorm(.975),nrow(d));crit[eg]<-qt(.975,d$n_instruments[eg]-2L)
  d[,`:=`(ci_low=beta-crit*se,ci_high=beta+crit*se,OR=exp(beta),OR_low=exp(beta-crit*se),OR_high=exp(beta+crit*se))]
  stopifnot(all((d$OR_low>1|d$OR_high<1)==(d$pval<.05)))
  write(d,'15_exclusion_estimates_CI_validated.csv')
  # Pair only against existing methods; 3-exposure MV-median may be new.
  old<-baseline[key(baseline,kmodel)%in%key(affected,kmodel)]
  stopifnot(all(key(old,kcoef)%in%key(d,kcoef)))
  cols<-c(kcoef,'stratum','n_instruments','beta','se','pval','OR','OR_low','OR_high')
  pair<-merge(old[,..cols],d[,..cols],by=c(kcoef,'stratum'),all=TRUE,suffixes=c('_retained','_excluded'))
  pair[,comparison_status:=ifelse(is.na(beta_retained),'new_estimator_no_baseline','paired')]
  pair[,`:=`(delta_beta=beta_excluded-beta_retained,relative_OR_change=OR_excluded/OR_retained-1,
    direction_reversal=beta_excluded*beta_retained<0,nominal_significance_changed=(pval_retained<.05)!=(pval_excluded<.05))]
  stopifnot(all(pair[comparison_status=='paired',n_instruments_excluded==n_instruments_retained-1L]))
  write(pair,'15_all_methods_paired.csv')
  # Direct weighted regression on BOTH retained and excluded inputs, independent
  # of the package estimators. Confirm saved Step 14 and new IVW point estimates.
  ivs<-list()
  for(i in seq_len(nrow(affected))) {
    m<-affected[i]; v<-before[key(before,kmodel)==key(m,kmodel)]
    ex<-if(m$family=='SVMR') unique(v$hormone) else c('testo','shbg',if(startsWith(m$group_id,'mvmr3_')) 'e')
    bx<-if(m$family=='SVMR') 'exposure_beta' else paste0('beta_',ex)
    calc<-function(v) {
      X<-as.matrix(v[,..bx]);w<-1/v$outcome_se^2;y<-v$outcome_beta_aligned
      stopifnot(qr(X)$rank==ncol(X));as.numeric(qr.solve(X*sqrt(w),y*sqrt(w)))
    }
    z<-v[tolower(SNP)!=tolower(target)]
    ivs[[i]]<-cbind(m[rep(1L,length(ex)),..kmodel],data.table(exposure=ex,
      method=if(m$family=='SVMR') 'Inverse variance weighted' else 'MV-IVW_random',
      beta_expected_retained=calc(v),beta_expected_excluded=calc(z)))
  }
  iv<-rbindlist(ivs); jj<-match_unique(iv,pair,kcoef)
  iv[,`:=`(beta_R_retained=pair$beta_retained[jj],beta_R_excluded=pair$beta_excluded[jj])]
  iv[,`:=`(abs_diff_retained=abs(beta_expected_retained-beta_R_retained),abs_diff_excluded=abs(beta_expected_excluded-beta_R_excluded))]
  write(iv,'15_IVW_independent_check.csv')
  stopifnot(all(iv$abs_diff_retained<1e-7),all(iv$abs_diff_excluded<1e-7))
  # Compare conditional F under the same two approximate covariance assumptions.
  f0<-rbindlist(list(
    read(report_dir,'14_full_conditional_F_paired.csv')[action==2L,.(scope='full',outcome,group_id,action,exposure,covariance_assumption,conditional_F=conditional_F_NO_BMI)],
    read(report_dir,'14_fixed_cluster_conditional_F_paired.csv')[action==2L,.(scope='fixed_cluster',outcome,group_id,action,exposure,covariance_assumption,conditional_F=conditional_F_NO_BMI)],
    read(report_dir,'14_rediscovered_conditional_F_comparison.csv')[,.(scope='rediscovered_cluster',outcome,group_id,action=2L,exposure,covariance_assumption,conditional_F)]),use.names=TRUE)
  f0<-f0[key(f0,kmodel)%in%key(affected,kmodel)]
  f1<-read(fit_dir,'MVMR_conditional_F.csv')
  f1[,scope:=counts$scope[match(key(f1,km0),key(counts,km0))]]
  jf<-match_unique(f1,f0,kF,TRUE)
  f1[,conditional_F_retained:=f0$conditional_F[jf]]
  setnames(f1,'conditional_F','conditional_F_excluded')
  f1[,`:=`(delta_F=conditional_F_excluded-conditional_F_retained,
    threshold_crossing=(conditional_F_retained>10)!=(conditional_F_excluded>10))]
  stopifnot(all(is.finite(f1$conditional_F_excluded)),all(is.finite(f1$conditional_F_retained)))
  write(f1,'15_conditional_F_paired.csv')
  write(data.table(file=files_used,md5=unname(tools::md5sum(files_used))),'15_input_manifest.csv')
  print(pair[method %in% c('Inverse variance weighted','MV-IVW_random'),.(scope,outcome,group_id,exposure,n_instruments_retained,n_instruments_excluded,OR_retained,OR_excluded,relative_OR_change)])
  print(f1[,.(scope,outcome,group_id,exposure,covariance_assumption,conditional_F_retained,conditional_F_excluded,threshold_crossing)])
  cat('Step 15 complete: ',out,'\nAffected models: ',nrow(affected),'; IVW checks: ',nrow(iv),'; maximum absolute IVW difference: ',max(c(iv$abs_diff_retained,iv$abs_diff_excluded)),'\n',sep='')
  cat('All original results retained. Exclusion is a sensitivity analysis, not an automatic change to primary IV membership.\n')
})
