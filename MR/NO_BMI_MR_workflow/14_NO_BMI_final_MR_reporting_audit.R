# Reporting-only step. Run from NO_BMI_MR_workflow/ after Steps 01-13.
# No estimators are fitted and no existing files are overwritten.
local({
  suppressPackageStartupMessages(library(data.table))
  root <- normalizePath(getwd(), mustWork=TRUE)
  # Set explicitly if several completed Step 06 comparison runs exist.
  comparison_dir <- NULL # see README.md
  median_dir <- NULL # optional explicit Step 04 (08A final) directory
  res <- file.path(root,'results')
  follow <- file.path(res,'mrclust_no_bmi','followup')
  base <- file.path(root,'baseline')
  cmp13 <- file.path(follow,'comparison')
  out <- file.path(res,'final_MR_reporting',format(Sys.time(),'%Y%m%d_%H%M%S'))
  # Use plain data.frames for indexing, including logical-column filters.
  files_used <- character()
  read <- function(...) {
    f <- file.path(...)
    if (!file.exists(f) || file.info(f)$size == 0) stop('Missing or empty required input: ',f)
    files_used <<- unique(c(files_used,normalizePath(f)))
    fread(f,data.table=FALSE,na.strings=c('NA',''))
  }
  choose_dir <- function(explicit, parent, required, prefix=NULL) {
    if (!is.null(explicit)) return(normalizePath(explicit,mustWork=TRUE))
    d <- list.dirs(parent,recursive=FALSE,full.names=TRUE)
    if(!is.null(prefix)) d <- d[startsWith(basename(d),prefix)]
    d <- d[vapply(d,function(x) all(file.exists(file.path(x,required))),logical(1))]
    if(length(d)!=1L) stop('Expected exactly one completed directory under ',parent,
      '; found ',length(d),'. Set comparison_dir or median_dir explicitly at top of script.')
    d
  }
  comparison_dir <- choose_dir(comparison_dir,file.path(res,'comparisons'),
    c('full_all_methods_paired.csv','cluster_all_methods_paired.csv','full_IVW_independent_check.csv','cluster_IVW_independent_check.csv','full_conditional_F_paired.csv','cluster_conditional_F_paired.csv'))
  median_dir <- choose_dir(median_dir,root,'08A_MVMR_Lasso_and_Median.csv','CleanMR_sensitivity_08A_final_')
  cat('Step 06 comparison: ',comparison_dir,'\nStep 04 median: ',median_dir,'\n',sep='')
  key <- c('outcome','group_id','action','exposure','method')
  ivkey <- setdiff(key,'method')
  fields <- c('stratum','n_instruments','beta','se','pval','OR','OR_low','OR_high')
  cols <- c(key,fields)
  req <- function(d,c,context) {
    missing <- setdiff(c,names(d))
    if(length(missing)) stop(context,': missing columns: ',paste(missing,collapse=', '))
  }
  keys <- function(d,k=key) {
    req(d,k,'Key')
    if(anyNA(d[,k,drop=FALSE])) stop('Missing key value')
    do.call(paste,c(unname(as.list(d[,k,drop=FALSE])),sep='\034'))
  }
  # Fail on duplicate model-method keys or unmatched sets.
  match_rows <- function(a,b,k=key,complete=TRUE) {
    ka <- keys(a,k); kb <- keys(b,k)
    if(anyDuplicated(ka)||anyDuplicated(kb)) stop('Duplicate keys in comparison')
    j <- match(ka,kb)
    if(anyNA(j)||(complete && length(ka)!=length(kb))) stop('Unmatched keys in comparison')
    j
  }
  near <- function(x,y,tol=1e-10) {
    length(x)==length(y) && all(is.finite(x)) && all(is.finite(y)) && all(abs(x-y)<=tol*pmax(1,abs(x),abs(y)))
  }
  normalise <- function(d) {req(d,cols,'MR estimates');d[,cols,drop=FALSE]}
  compare_points <- function(a,b,context,complete=TRUE,check_CI=FALSE) {
    j <- match_rows(a,b,complete=complete)
    for(v in c('beta','se','pval','OR',if(check_CI)c('OR_low','OR_high'))) {
      if(!near(a[[v]],b[[v]][j])) stop(context,': mismatch in ',v)
    }
    if(!all(a$n_instruments==b$n_instruments[j]) || !all(a$stratum==b$stratum[j])) stop(context,': count/stratum mismatch')
    invisible(j)
  }
  med <- function(d) {
    d <- d[d$method=='MV-Median',,drop=FALSE]
    stopifnot(nrow(d)==18L,all(d$bootstrap_iterations==10000L))
    d$method <- 'MV-Median_bootstrap10000';d$action<-2L;d$n_instruments<-d$n_SNPs
    normalise(d)
  }
  # Source of truth for full and fixed-cluster comparisons: Step 06.
  # Reconcile against actual estimator outputs (including Step 04 median).
  fp <- read(comparison_dir,'full_all_methods_paired.csv')
  cp <- read(comparison_dir,'cluster_all_methods_paired.csv')
  unpack <- function(p,suffix,scope,adj) {
    suff <- paste0(fields,suffix);req(p,c(key,suff,'comparison_status'),'Paired results')
    stopifnot(all(p$comparison_status=='paired'))
    d <- p[,c(key,suff),drop=FALSE];names(d)<-cols
    d$scope<-scope;d$BMI_adjustment<-adj;d
  }
  full_B <- unpack(fp,'_BMI','full','BMI')
  full_N <- unpack(fp,'_NO_BMI','full','NO_BMI')
  fixed_B <- unpack(cp,'_BMI','fixed_cluster','BMI')
  fixed_N <- unpack(cp,'_NO_BMI','fixed_cluster','NO_BMI')
  stopifnot(nrow(full_B)==612L,nrow(full_N)==612L,nrow(fixed_B)==190L,nrow(fixed_N)==190L)
  full_B0 <- rbind(normalise(read(base,'MR_results_combined_tidy.csv')),med(read(base,'08A_MVMR_Lasso_and_Median(1).csv')))
  full_N0 <- rbind(normalise(read(res,'full','MR_results_combined_tidy.csv')),med(read(median_dir,'08A_MVMR_Lasso_and_Median.csv')))
  compare_points(full_B,full_B0,'Full BMI vs Step 06',check_CI=TRUE)
  compare_points(full_N,full_N0,'Full NO_BMI vs Step 06',check_CI=TRUE)
  compare_points(fixed_B,normalise(read(base,'cluster_baseline_estimates.csv')),'Fixed BMI vs Step 06',check_CI=TRUE)
  compare_points(fixed_N,normalise(read(res,'cluster','MR_results_combined_tidy.csv')),'Fixed NO_BMI vs Step 06',check_CI=TRUE)
  # Use actual Step 10/12 source outputs, NOT the empty opposite-family files.
  sv0 <- read(follow,'svmr','SVMR_results_all_methods.csv')
  mv0 <- read(follow,'mvmr','MVMR_results_all_methods.csv')
  stopifnot(nrow(sv0)==46L,nrow(mv0)==180L,all(sv0$action==2L),all(mv0$action==2L))
  new0 <- rbind(normalise(sv0),normalise(mv0))
  new <- new0;new$scope<-'rediscovered_cluster';new$BMI_adjustment<-'NO_BMI'
  compare_points(normalise(sv0),normalise(read(follow,'svmr','MR_results_combined_tidy.csv')),'Step 10 tidy',check_CI=TRUE)
  compare_points(normalise(mv0),normalise(read(follow,'mvmr','MR_results_combined_tidy.csv')),'Step 12 tidy',check_CI=TRUE)
  three <- read(cmp13,'rediscovered_all_methods_comparison.csv')
  compare_points(new,three,'Step 13 vs actual estimates',check_CI=TRUE)
  meta <- read(cmp13,'final_instrument_counts.csv')
  stopifnot(nrow(meta)==34L,sum(meta$model_family=='SVMR')==16L,sum(meta$model_family=='MVMR')==18L)
  # Check the previous independent IVW validations against current points.
  validate_IVW <- function(d,ch,n,expected_n,actual_n,expected_beta,actual_beta) {
    iv <- d[d$method %in% c('Wald ratio','Inverse variance weighted','MV-IVW_random'),,drop=FALSE]
    j <- match_rows(iv,ch,ivkey)
    stopifnot(nrow(iv)==n,all(iv$n_instruments==ch[[expected_n]][j]),all(iv$n_instruments==ch[[actual_n]][j]),
      near(iv$beta,ch[[actual_beta]][j]),near(iv$beta,ch[[expected_beta]][j],1e-7))
    data.frame(scope=unique(iv$scope),n_checked=n,max_abs_beta_difference=max(abs(iv$beta-ch[[expected_beta]][j])))
  }
  ivchecks <- rbind(
    validate_IVW(full_N,read(comparison_dir,'full_IVW_independent_check.csv'),180L,'n_instruments_expected','n_instruments_R','beta_expected','beta'),
    validate_IVW(fixed_N,read(comparison_dir,'cluster_IVW_independent_check.csv'),44L,'n_instruments_expected','n_instruments_R','beta_expected','beta'),
    validate_IVW(new,read(cmp13,'rediscovered_IVW_independent_check.csv'),52L,'n_expected','n_instruments','beta_expected','beta'))
  # Inspect the actual returned inference convention. We know from the estimator
  # implementation and the uploaded CSVs that SVMR Egger uses t(n-2), all other
  # listed estimators use normal-based Wald inference (including MV-Egger).
  # Refuse unexpected methods or p-values instead of inferring df by trial/error.
  allowed <- c('Wald ratio','Inverse variance weighted','Weighted median','MR Egger',
    'MV-IVW_random','MV-IVW_fixed','MV-Egger_oriented_to_testo','MV-Lasso','MV-Median_bootstrap10000')
  d <- rbind(full_B,full_N,fixed_B,fixed_N,new)
  stopifnot(nrow(d)==1830L,!anyDuplicated(keys(d,c('scope','BMI_adjustment',key))),all(d$method %in% allowed))
  numeric_cols <- c('action','n_instruments','beta','se','pval','OR','OR_low','OR_high')
  stopifnot(all(vapply(d[numeric_cols],function(x) all(is.finite(x)),logical(1))),
    all(d$se>0),all(d$n_instruments>=1 & d$n_instruments==as.integer(d$n_instruments)),all(d$pval>=0 & d$pval<=1),
    all(d$OR>0 & d$OR_low>0 & d$OR_high>0),near(d$OR,exp(d$beta)))
  eg <- d$method=='MR Egger';stopifnot(sum(eg)==133L,all(d$n_instruments[eg]>2L))
  d$inference <- ifelse(eg,'t (K-2)','normal')
  d$df <- NA_integer_;d$df[eg] <- d$n_instruments[eg]-2L
  stat <- abs(d$beta/d$se)
  d$p_recalculated <- 2*pnorm(-stat)
  d$p_recalculated[eg] <- 2*pt(-stat[eg],df=d$df[eg])
  d$p_abs_difference <- abs(d$p_recalculated-d$pval)
  # Relative check for non-underflowed small p-values, in addition to absolute check.
  p_ok <- d$p_abs_difference <= 1e-10 &
    (pmax(d$p_recalculated,d$pval)<1e-280 | d$p_abs_difference <= 1e-7*pmax(d$p_recalculated,d$pval,1e-280))
  if(!all(p_ok)) {print(d[!p_ok,c(key,'scope','BMI_adjustment','pval','p_recalculated')]);stop('Stored p-values do not reproduce under expected inference convention')}
  d$OR_low_original <- d$OR_low;d$OR_high_original<-d$OR_high
  lo <- log(d$OR_low);hi <- log(d$OR_high)
  crit <- rep(1.96,nrow(d));crit[eg] <- qt(0.975,df=d$df[eg])
  # Check source CIs: allow old 1.96 or exact qnorm, and already corrected t CIs.
  agrees <- function(c) abs(lo-(d$beta-c*d$se))<=1e-9 & abs(hi-(d$beta+c*d$se))<=1e-9
  normal_ok <- agrees(rep(1.96,nrow(d))) | agrees(rep(qnorm(.975),nrow(d)))
  target_ok <- agrees(crit)
  if(!all(normal_ok | (eg & target_ok))) stop('Unexpected source CI formula: inspect before reporting')
  d$CI_action <- ifelse(eg,ifelse(target_ok,'t_CI_already_correct','corrected_to_t'),'normal_CI_retained')
  d$ci_low <- lo;d$ci_high<-hi
  d$ci_low[eg]<-d$beta[eg]-crit[eg]*d$se[eg];d$ci_high[eg]<-d$beta[eg]+crit[eg]*d$se[eg]
  d$OR_low[eg]<-exp(d$ci_low[eg]);d$OR_high[eg]<-exp(d$ci_high[eg])
  d$CI_p_agreement_before <- ((d$OR_low_original>1 | d$OR_high_original<1)==(d$pval<.05))
  d$CI_p_agreement_after <- ((d$OR_low>1 | d$OR_high<1)==(d$pval<.05))
  if(!all(d$CI_p_agreement_after)) {print(d[!d$CI_p_agreement_after,c(key,'pval','OR_low','OR_high')]);stop('Unresolved CI/p mismatch')}
  # Confirm optional manually corrected Step 10 file without depending on it.
  corrected_file <- file.path(follow,'svmr','SVMR_results_all_methods_CI_corrected.csv')
  if(file.exists(corrected_file)) {
    corrected <- read(corrected_file)
    compare_points(d[d$scope=='rediscovered_cluster' & startsWith(d$group_id,'svmr_'),],corrected,'Manual Step 10 correction',check_CI=TRUE)
  }
  # Validate unchanged point estimates across the full reporting table.
  orig <- rbind(full_B,full_N,fixed_B,fixed_N,new)
  stopifnot(identical(d[,setdiff(cols,c('OR_low','OR_high'))],orig[,setdiff(cols,c('OR_low','OR_high'))]))
  # Correct paired sensitivity tables without modifying the source files.
  correct_pair <- function(p,scope) {
    for(adj in c('BMI','NO_BMI')) {
      x <- d[d$scope==scope & d$BMI_adjustment==adj,]
      j <- match_rows(p,x)
      for(v in c('OR_low','OR_high','ci_low','ci_high','inference','df','CI_action')) p[[paste0(v,'_',adj)]]<-x[[v]][j]
    }
    p
  }
  fp_out <- correct_pair(fp,'full');cp_out<-correct_pair(cp,'fixed_cluster')
  # Correct three-stage comparison by actual keys, preserving NA for new models.
  nd <- d[d$scope=='rediscovered_cluster',]
  j <- match_rows(three,nd)
  for(v in c('OR_low','OR_high','ci_low','ci_high','inference','df','CI_action')) three[[v]]<-nd[[v]][j]
  for(adj in c('BMI','NO_BMI')) {
    old <- d[d$scope=='fixed_cluster' & d$BMI_adjustment==adj,]
    ii <- which(!is.na(three$old_group_id))
    lookup <- three[ii,key,drop=FALSE];lookup$group_id<-three$old_group_id[ii]
    jj <- match(keys(lookup),keys(old)) # historical comparator may be shared by two new selections
    present <- !is.na(jj)
    s <- paste0('_fixed_',adj)
    if(!all(present==!is.na(three[[paste0('beta',s)]][ii]))) stop('Step 13 historical comparator mismatch')
    ii<-ii[present];jj<-jj[present]
    stopifnot(near(three[[paste0('beta',s)]][ii],old$beta[jj]),near(three[[paste0('se',s)]][ii],old$se[jj]),near(three[[paste0('pval',s)]][ii],old$pval[jj]),all(three[[paste0('n_instruments',s)]][ii]==old$n_instruments[jj]))
    for(v in c('OR_low','OR_high')) three[[paste0(v,s)]][ii]<-old[[v]][jj]
    for(v in c('ci_low','ci_high','inference','df','CI_action')) {
      vv<-rep(NA,nrow(three));vv[ii]<-old[[v]][jj];three[[paste0(v,s)]]<-vv
    }
  }
  # Figure-ready rows. Keep all methods in the definitive long table; only
  # display agreed IVW/median/Egger methods in figures. Primary_selection is
  # a membership rule, NOT confirmatory causal evidence for a cluster.
  f <- d[d$scope=='full' & d$BMI_adjustment=='NO_BMI' & d$action==2L,]
  f$analysis_family <- ifelse(startsWith(f$group_id,'svmr_'),'SVMR','MVMR')
  f$instrument_set <- 'Full IV set'
  f$cluster_label <- NA_character_;f$selection_role<-NA_character_;f$selection_family<-NA_character_
  f$exploratory_small_cluster <- FALSE
  f$primary_selection <- TRUE
  r <- nd
  mk <- c('outcome','group_id','stratum');stopifnot(!anyDuplicated(keys(meta,mk)))
  j <- match(keys(r,mk),keys(meta,mk));stopifnot(!anyNA(j),all(r$n_instruments==meta$n_final[j]))
  for(v in c('cluster_label','selection_role','selection_family','primary_selection','exploratory_small_cluster','t_subset','s_subset')) r[[v]]<-meta[[v]][j]
  r$analysis_family<-meta$model_family[j]
  r$instrument_set <- r$cluster_label
  m <- r$analysis_family=='MVMR'
  # A subset IDs are based on canonical BMI-reference classes, not raw new class numbers.
  r$instrument_set[m] <- paste0(ifelse(grepl('class_2$|^T2_',r$t_subset[m]),'T2','T1'),'+S1')
  r$cluster_label[m]<-r$instrument_set[m]
  # Add actual conditional F flags for full and rediscovered MVMR models.
  ff <- read(comparison_dir,'full_conditional_F_paired.csv')
  cf <- read(comparison_dir,'cluster_conditional_F_paired.csv')
  rf <- read(cmp13,'rediscovered_conditional_F_comparison.csv')
  stopifnot(nrow(ff)==216L,nrow(cf)==60L,nrow(rf)==72L)
  stopifnot(all(is.finite(ff$conditional_F_NO_BMI)),all(is.finite(cf$conditional_F_NO_BMI)),all(is.finite(rf$conditional_F)))
  add_F <- function(x,F,fc) {
    x$conditional_F_phenotypic<-NA_real_;x$conditional_F_zero<-NA_real_;x$model_weak_F<-NA
    ik<-ivkey
    for(a in c('phenotypic_correlation','zero_covariance')) {
      z<-F[F$covariance_assumption==a,];stopifnot(!anyDuplicated(keys(z,ik)))
      j<-match(keys(x,ik),keys(z,ik))
      x[[if(a=='phenotypic_correlation') 'conditional_F_phenotypic' else 'conditional_F_zero']]<-z[[fc]][j]
    }
    is_mv<-x$analysis_family=='MVMR';stopifnot(all(is.finite(x$conditional_F_phenotypic[is_mv])),all(is.finite(x$conditional_F_zero[is_mv])))
    km<-c('outcome','group_id','action');weak<-tapply(F[[fc]]<=10,keys(F,km),any)
    x$model_weak_F[is_mv]<-as.logical(weak[keys(x[is_mv,],km)])
    stopifnot(!anyNA(x$model_weak_F[is_mv]));x
  }
  f<-add_F(f,ff,'conditional_F_NO_BMI');r<-add_F(r,rf,'conditional_F')
  show_methods<-c('Wald ratio','Inverse variance weighted','Weighted median','MR Egger','MV-IVW_random','MV-Median_bootstrap10000','MV-Egger_oriented_to_testo')
  fig4a<-f[f$stratum!='hrt' & f$analysis_family=='SVMR' & f$exposure=='e' & f$method %in% c('Wald ratio','Inverse variance weighted'),]
  f4full<-f[f$stratum!='hrt' & f$exposure %in% c('testo','shbg') & (f$analysis_family=='SVMR'|startsWith(f$group_id,'mvmr2_')) & f$method %in% show_methods,]
  f4cluster<-r[r$primary_selection==TRUE & (r$analysis_family=='SVMR' | (!is.na(r$selection_family)&r$selection_family=='A')) & r$method %in% show_methods,]
  fig4b<-as.data.frame(rbindlist(list(f4full,f4cluster),fill=TRUE))
  fig5<-f[f$stratum=='hrt' & (f$analysis_family=='SVMR'|f$group_id=='mvmr3_hrt') & f$method %in% show_methods,]
  stopifnot(nrow(fig4a)==6L,length(unique(fig4b$group_id[fig4b$scope=='rediscovered_cluster']))==22L,
    sum(fig4b$scope=='rediscovered_cluster' & fig4b$method %in% c('Inverse variance weighted','MV-IVW_random'))==30L)
  # Include the direct plot inputs for MR-Clust scatter (not MR re-estimation).
  scatter<-read(res,'mrclust_no_bmi','discovery','mrclust_all_SNP_assignments.csv')
  stopifnot(nrow(scatter)==806L)
  cluster_comparison<-read(res,'mrclust_no_bmi','comparison','cluster_membership_comparison.csv')
  stability_comparison<-read(res,'mrclust_no_bmi','comparison','seed_stability_both_specifications.csv')
  stopifnot(nrow(cluster_comparison)==14L,all(cluster_comparison$reciprocal_best))
  scatter$model <- paste(scatter$outcome,scatter$stratum,scatter$hormone,sep='__')
  cm <- cluster_comparison
  stopifnot(!anyDuplicated(keys(cm,c('model','cluster_NO_BMI'))))
  j <- match(paste(scatter$model,scatter$cluster_class,sep='\034'),keys(cm,c('model','cluster_NO_BMI')))
  sub <- scatter$is_substantive==TRUE
  stopifnot(all(!is.na(j[sub])),all(is.na(j[!sub])))
  scatter$figure_cluster_label <- as.character(scatter$cluster_class)
  scatter$figure_cluster_label[sub] <- paste0(ifelse(scatter$hormone[sub]=='testo','T','S'),cm$cluster_BMI[j[sub]])
  sel <- read(follow,'prepared_svmr','selected_SNPs.csv')
  sel <- sel[sel$primary_selection==TRUE,]
  sk <- c('model','SNP');stopifnot(!anyDuplicated(keys(sel,sk)),!anyDuplicated(keys(scatter,sk)))
  j <- match(keys(scatter,sk),keys(sel,sk))
  scatter$selected_for_SVMR <- !is.na(j)
  stopifnot(sum(scatter$selected_for_SVMR)==nrow(sel),all(scatter$high_prob[scatter$selected_for_SVMR]),all(scatter$is_substantive[scatter$selected_for_SVMR]))
  scatter$SVMR_selection_role <- sel$selection_role[j]
  # No new fit errors should be silently incorporated.
  for(path in c(file.path(res,'full'),file.path(res,'cluster'),file.path(follow,'svmr'),file.path(follow,'mvmr'))) {
    err<-read(path,'method_errors.csv');if(nrow(err)) stop('Review method errors in ',path)
  }
  if(nrow(read(median_dir,'08A_method_errors.csv'))) stop('Review Step 04 method errors')
  # All validations passed. Write only now, into a new timestamped directory.
  if(dir.exists(out)) stop('Output directory exists: ',out)
  dir.create(out,recursive=TRUE)
  write <- function(x,n) fwrite(x,file.path(out,n),na='NA')
  audit<-aggregate(cbind(n_rows=rep(1L,nrow(d)),n_Egger=as.integer(eg),n_CI_changed=as.integer(d$CI_action=='corrected_to_t'),n_mismatch_before=as.integer(!d$CI_p_agreement_before),n_mismatch_after=as.integer(!d$CI_p_agreement_after))~scope+BMI_adjustment,data=d,FUN=sum)
  method_audit<-as.data.frame(as.data.table(d)[,.(n_rows=.N, max_abs_p_difference=max(p_abs_difference), n_CI_changed=sum(CI_action=='corrected_to_t'), n_mismatch_before=sum(!CI_p_agreement_before), n_mismatch_after=sum(!CI_p_agreement_after)),by=.(scope,BMI_adjustment,method,inference)])
  write(audit,'14_CI_audit_summary.csv');write(method_audit,'14_inference_by_method.csv');write(ivchecks,'14_IVW_numerical_audit.csv')
  write(d[eg,],'14_Egger_CI_correction_details.csv')
  write(d,'14_all_MR_estimates_validated.csv')
  write(fp_out,'14_full_all_methods_paired_CI_corrected.csv');write(cp_out,'14_fixed_cluster_all_methods_paired_CI_corrected.csv');write(three,'14_rediscovered_all_methods_comparison_CI_corrected.csv')
  write(f,'14_full_NO_BMI_action2.csv');write(r,'14_rediscovered_NO_BMI_action2.csv');write(meta,'14_final_cluster_instrument_counts.csv')
  write(fig4a,'14_Figure4a_E2_SVMR.csv');write(fig4b,'14_Figure4b_T_SHBG_MR.csv');write(scatter,'14_Figure4c_MRClust_assignments.csv');write(fig5,'14_Figure5_HRT_MR.csv')
  write(ff,'14_full_conditional_F_paired.csv');write(cf,'14_fixed_cluster_conditional_F_paired.csv');write(rf,'14_rediscovered_conditional_F_comparison.csv')
  write(cluster_comparison,'14_cluster_membership_comparison.csv');write(stability_comparison,'14_cluster_seed_stability.csv')
  write(data.frame(file=files_used,md5=unname(tools::md5sum(files_used))),'14_input_manifest.csv')
  writeLines(c('Reporting-only audit: no model refitting; original files untouched.',
    'Primary MR: BMI-unadjusted estimates, action 2, overall EC. Type I EC is a subtype sensitivity.',
    'All cluster-restricted MR is exploratory and outcome-informed; primary_selection is a membership choice.',
    'Approach A for figure MVMR; high-confidence/stable-core SVMR; Approach B retained in full tables.',
    'All normal-based CIs retained; only SVMR MR Egger uses t(K-2).',
    'Conditional F covariance matrices remain approximations. Both covariance assumptions retained.',
    'Not covered: MR-PRESSO, HRT leave-one-out, intercept/heterogeneity diagnostics, rs630372 exclusion, BMI-inclusive MVMR, sampling/participant-comparability assessment.',
    'This does not certify causal validity, or constitute a final manuscript statistical review.'),file.path(out,'14_reporting_scope.txt'))
  capture.output(sessionInfo(),file=file.path(out,'14_R_sessionInfo.txt'))
  print(audit,row.names=FALSE);print(ivchecks,row.names=FALSE)
  cat('All ',nrow(d),' coefficient rows audited; ',sum(eg),' SVMR Egger rows; ',sum(!d$CI_p_agreement_after),' remaining CI/p mismatches.\n',sep='')
  cat('Figure rows: 4a=',nrow(fig4a),'; 4b=',nrow(fig4b),'; 4c=',nrow(scatter),'; 5=',nrow(fig5),' (both outcomes).\n',sep='')
  cat('Reporting audit complete: ',out,'\n',sep='')
})
