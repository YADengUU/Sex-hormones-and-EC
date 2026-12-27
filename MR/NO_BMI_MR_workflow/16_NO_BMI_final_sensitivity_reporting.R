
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

# Reporting only. Run from NO_BMI_MR_workflow. Original outputs untouched.
local({
  suppressPackageStartupMessages(library(data.table))
  root <- normalizePath(getwd(), mustWork=TRUE)
  d14 <- study_dir(file.path(root, "results", "final_MR_reporting"), "20", "EC_STEP14")
  d15 <- study_dir(file.path(root, "results", "weak_IV_sensitivity"), "20", "EC_STEP15")
  dp <- study_dir(root, "CleanMR_PRESSO_08B_FINAL_IVs_final_", "EC_PRESSO")
  d04 <- study_dir(root, "CleanMR_sensitivity_08A_final_", "EC_STEP04")
  out <- file.path(root,'results','final_MR_consolidated',format(Sys.time(),'%Y%m%d_%H%M%S'))
  files <- character()
  rd <- function(...) {f<-file.path(...);if(!file.exists(f)||file.info(f)$size==0) stop('Missing/empty input: ',f);files<<-unique(c(files,normalizePath(f)));fread(f,na.strings=c('NA',''),showProgress=FALSE)}
  k <- c('scope','outcome','group_id','action','exposure','method')
  km <- c('scope','outcome','group_id','action')
  kf <- c(km,'exposure','covariance_assumption')
  key <- function(d,cols) {stopifnot(all(cols %in% names(d)),!anyNA(d[,..cols]));do.call(paste,c(as.list(d[,..cols]),sep='\034'))}
  near <- function(a,b,tol=1e-9) length(a)==length(b)&&all(is.finite(a)&is.finite(b))&&all(abs(a-b)<=tol*pmax(1,abs(a),abs(b)))
  match1 <- function(a,b,cols) {stopifnot(!anyDuplicated(key(b,cols)));j<-match(key(a,cols),key(b,cols));stopifnot(!anyNA(j));j}
  f <- rd(d14,'14_full_NO_BMI_action2.csv');r <- rd(d14,'14_rediscovered_NO_BMI_action2.csv')
  x <- rd(d15,'15_exclusion_estimates_CI_validated.csv');pair <- rd(d15,'15_all_methods_paired.csv');fs <- rd(d15,'15_conditional_F_paired.csv')
  scan <- rd(d15,'15_model_membership_scan.csv');affected <- scan[n_target==1L]
  stopifnot(nrow(f)==217L,nrow(r)==226L,nrow(x)==56L,nrow(affected)==6L,all(affected$scope=='full'),all(x$scope=='full'),all(x$action==2L),!anyDuplicated(key(x,k)),!anyDuplicated(key(f,k)),!anyDuplicated(key(r,k)),nrow(fs)==20L)
  stopifnot(setequal(key(unique(x[,..km]),km),key(affected,km)))
  stopifnot(all(x$n_instruments==affected$n_after_exclusion[match1(x,affected,km)]))
  iv <- rd(d15,'15_IVW_independent_check.csv');stopifnot(nrow(iv)==12L,all(iv$abs_diff_excluded<1e-7),all(iv$abs_diff_retained<1e-7))
  stopifnot(nrow(rd(d15,'estimates','method_errors.csv'))==0L)
  # Replace all paired coefficients from the affected full models. No cluster replacements.
  # Keep new non-HRT 3-exposure MV-median records separately: no matched old estimate.
  paired <- f[key(f,km)%in%key(affected,km)]
  j <- match1(paired,x,k);jp <- match1(paired,pair,k)
  stopifnot(nrow(paired)==50L,near(paired$beta,pair$beta_retained[jp]),near(paired$se,pair$se_retained[jp]),near(x$beta[j],pair$beta_excluded[jp]),all(paired$n_instruments==x$n_instruments[j]+1L))
  extra <- x[!key(x,k)%in%key(f,k)]
  stopifnot(nrow(extra)==6L,all(extra$group_id=='mvmr3_post'),all(extra$method=='MV-Median_bootstrap10000'))
  patch <- function(d) {
    d <- copy(d);d[,estimate_source:='Step14'];i<-which(key(d,k)%in%key(x,k));j<-match(key(d,k)[i],key(x,k))
    d[i,estimate_source:='Step15'];d[,rs630372_excluded:=estimate_source=='Step15']
    if(length(i)) for(nm in c('n_instruments','beta','se','pval','OR','OR_low','OR_high','ci_low','ci_high')) if(nm%in%names(d)) set(d,i,nm,x[[nm]][j])
    # Refresh derived inference fields, not old CI-audit history. Step14 original file retains history.
    eg<-d$method=='MR Egger';new_df<-ifelse(eg,d$n_instruments-2L,NA_integer_)
    p<-2*pnorm(-abs(d$beta/d$se));p[eg]<-2*pt(-abs(d$beta[eg]/d$se[eg]),new_df[eg]);stopifnot(near(p,d$pval),all((d$OR_low>1|d$OR_high<1)==(d$pval<.05)))
    d[,`:=`(inference=ifelse(eg,'t (K-2)','normal'),df=new_df,p_recalculated=p,p_abs_difference=abs(p-pval),CI_p_agreement_after=TRUE)]
    for(nm in intersect(c('OR_low_original','OR_high_original','CI_p_agreement_before'),names(d))) d[i,(nm):=NA]
    if('CI_action'%in%names(d)) d[i,CI_action:='Step15_validated_CI']
    # Replace conditional F for both assumptions and recompute model flags.
    for(a in c('phenotypic_correlation','zero_covariance')) {
      s<-fs[covariance_assumption==a];kk<-setdiff(kf,'covariance_assumption');idx<-match(key(d,kk),key(s,kk));ii<-which(!is.na(idx));nm<-if(a=='phenotypic_correlation') 'conditional_F_phenotypic' else 'conditional_F_zero'
      if(nm%in%names(d)) set(d,ii,nm,s$conditional_F_excluded[idx[ii]])
    }
    if('model_weak_F'%in%names(d)) d[analysis_family=='MVMR',model_weak_F:=any(conditional_F_phenotypic<=10|conditional_F_zero<=10),by=km]
    d
  }
  final <- patch(f);stopifnot(sum(final$rs630372_excluded)==50L,nrow(final)==217L)
  ff<-rd(d14,'14_full_conditional_F_paired.csv')[action==2L];ff[,scope:='full'];ff[,conditional_F_final:=conditional_F_NO_BMI];j<-match(key(ff,kf),key(fs,kf));ii<-which(!is.na(j));stopifnot(length(ii)==20L,near(ff$conditional_F_NO_BMI[ii],fs$conditional_F_retained[j[ii]]));ff[ii,conditional_F_final:=fs$conditional_F_excluded[j[ii]]];ff[,estimate_source:=ifelse(seq_len(.N)%in%ii,'Step15','Step14')]
  # MR-PRESSO: keep censored Monte Carlo p-values as text, retain raw audit values.
  main<-rd(dp,'08B_PRESSO_main_estimates.csv');g<-rd(dp,'08B_PRESSO_global_distortion.csv');o<-rd(dp,'08B_PRESSO_outlier_per_SNP.csv');status<-rd(dp,'08B_PRESSO_model_status.csv');v<-rd(dp,'08B_PRESSO_raw_IVW_validation.csv');err<-rd(dp,'08B_PRESSO_method_errors.csv')
  mk<-c('family','outcome','group_id');pk<-c(mk,'exposure_id');stopifnot(nrow(g)==23L,nrow(status)==32L,sum(status$status=='ok')==23L,sum(status$status=='skipped')==9L,nrow(err)==0L,nrow(main)==66L,nrow(v)==33L,all(v$abs_difference<1e-9),all(g$nb_distributions==20000L),!anyDuplicated(key(main,c(pk,'PRESSO_analysis'))))
  # A bound '<x' is counted significant only when x<=alpha. Never turn bounds into exact p-values.
  pbound <- function(z) suppressWarnings(as.numeric(sub('^<\\s*','',as.character(z))))
  sig <- function(z) {b<-pbound(z);!is.na(b)&(b<.05|(startsWith(as.character(z),'<')&b==.05))}
  g[,global_significant:=sig(global_Pvalue_reported)];o[,outlier_significant:=sig(Pvalue)]
  so<-o[outlier_significant==TRUE];oc<-so[,.N,by=mk];j<-match(key(g,mk),key(oc,mk));n<-oc$N[j];n[is.na(n)]<-0L;stopifnot(all(n==g$n_outliers_reported),sum(n)==19L,sum(n>0)==11L,all(g$global_significant[n>0]))
  main[,n_outliers_reported:=g$n_outliers_reported[match1(main,g,mk)]]
  empty<-main[!is.finite(beta)|!is.finite(se)|!is.finite(pval)];stopifnot(nrow(empty)==20L,all(empty$PRESSO_analysis=='Outlier-corrected'),all(empty$n_outliers_reported==0L))
  m<-main[is.finite(beta)&is.finite(se)&is.finite(pval)];stopifnot(nrow(m)==46L,sum(m$PRESSO_analysis=='Raw')==33L,sum(m$PRESSO_analysis=='Outlier-corrected')==13L)
  m[,n_fit:=n_SNPs-ifelse(PRESSO_analysis=='Outlier-corrected',n_outliers_reported,0L)];m[,degrees_freedom:=n_fit-k_exposures];stopifnot(all(m$degrees_freedom>=1L),all(m$se>0))
  m[,p_reconstructed_t:=2*pt(-abs(beta/se),degrees_freedom)];stopifnot(near(m$p_reconstructed_t,m$pval),near(m$OR,exp(m$beta)))
  m[,`:=`(OR_low_original=OR_low,OR_high_original=OR_high,OR_low=exp(beta-qt(.975,degrees_freedom)*se),OR_high=exp(beta+qt(.975,degrees_freedom)*se))]
  stopifnot(all((m$OR_low>1|m$OR_high<1)==(m$pval<.05)))
  m[,exposure:=ifelse(family=='SVMR',sub('^svmr_[^_]+_','',group_id),sub('^beta_','',exposure_id))]
  raw<-m[PRESSO_analysis=='Raw'];cor<-m[PRESSO_analysis=='Outlier-corrected'];j<-match1(raw,v,pk);stopifnot(near(raw$beta,v$PRESSO_raw_beta[j]),near(raw$beta,v$independent_beta[j]))
  ref<-final[method%in%c('Inverse variance weighted','MV-IVW_random')];j<-match1(raw,ref,c('outcome','group_id','exposure'));stopifnot(near(raw$beta,ref$beta[j]),all(raw$n_SNPs==ref$n_instruments[j]))
  cp<-merge(raw[,c(pk,'exposure','beta','se','pval','OR','OR_low','OR_high','n_fit'),with=FALSE],cor[,c(pk,'beta','se','pval','OR','OR_low','OR_high','n_fit'),with=FALSE],by=pk,suffixes=c('_raw','_corrected'));stopifnot(nrow(cp)==13L)
  cp[,`:=`(relative_OR_change=OR_corrected/OR_raw-1,direction_reversal=beta_raw*beta_corrected<0,nominal_significance_changed=(pval_raw<.05)!=(pval_corrected<.05))]
  g[,distortion_original_raw:=as.character(distortion_Pvalue_reported)];g[,distortion_p_reportable:=suppressWarnings(as.numeric(distortion_Pvalue_reported))];g[k_exposures>1L,distortion_p_reportable:=NA_real_];stopifnot(all(is.na(g$distortion_p_reportable)|g$distortion_p_reportable>=0&g$distortion_p_reportable<=1))
  g[,distortion_reporting_note:=ifelse(k_exposures>1L,'Not reported: invalid multivariable package p-value convention','SVMR distortion p if available')]
  # Figure inputs: patch exact Step14 selection, no re-selection. Discovery is explicitly prior to weak-IV exclusion.
  a<-patch(rd(d14,'14_Figure4a_E2_SVMR.csv'));b<-patch(rd(d14,'14_Figure4b_T_SHBG_MR.csv'));c4<-rd(d14,'14_Figure4c_MRClust_assignments.csv');h<-patch(rd(d14,'14_Figure5_HRT_MR.csv'))
  stopifnot(nrow(a)==6L,nrow(b)==160L,nrow(c4)==806L,nrow(h)==28L,sum(b$rs630372_excluded)==18L,!any(a$rs630372_excluded),!any(h$rs630372_excluded))
  c4[,excluded_from_final_full_SVMR:=SNP=='rs630372'&stratum=='post'&hormone=='shbg'];stopifnot(sum(c4$excluded_from_final_full_SVMR)==2L,!any(c4$selected_for_SVMR[c4$excluded_from_final_full_SVMR]));c4[,discovery_specification:='BMI-unadjusted original selected set (before targeted weak-IV exclusion)']
  # HRT leave-one-out already computed by Step04. Validate full-fit baseline.
  loo<-rd(d04,'08A_HRT_LOO_per_SNP.csv');stopifnot(nrow(loo)==46L,!anyDuplicated(key(loo,c('outcome','group_id','exposure','removed_SNP'))))
  j<-match1(loo,ref,c('outcome','group_id','exposure'));stopifnot(near(loo$beta_full,ref$beta[j]),near(loo$se_full,ref$se[j]),all(loo$n_remaining==ref$n_instruments[j]-1L),near(loo$pval_LOO,2*pnorm(-abs(loo$beta_LOO/loo$se_LOO))))
  loo[,`:=`(OR_LOO=exp(beta_LOO),OR_low_LOO=exp(beta_LOO-1.96*se_LOO),OR_high_LOO=exp(beta_LOO+1.96*se_LOO))]
  if(dir.exists(out)) stop('Refusing overwrite: ',out);dir.create(out,recursive=TRUE)
  wr<-function(d,n) fwrite(d,file.path(out,n),na='NA')
  wr(final,'16_full_primary_action2.csv');wr(r,'16_rediscovered_cluster_action2.csv');wr(extra,'16_additional_secondary_MVmedian.csv');wr(ff,'16_full_conditional_F_final.csv');wr(pair,'16_weak_IV_paired.csv');wr(fs,'16_weak_IV_conditional_F_paired.csv');wr(scan,'16_weak_IV_membership_scan.csv')
  wr(m,'16_PRESSO_t_based_CIs.csv');wr(g,'16_PRESSO_global_clean.csv');wr(so,'16_PRESSO_significant_outliers.csv');wr(o,'16_PRESSO_all_outlier_tests.csv');wr(cp,'16_PRESSO_raw_corrected_paired.csv');wr(empty,'16_PRESSO_empty_rows_audit.csv');wr(status,'16_PRESSO_model_status.csv');wr(v,'16_PRESSO_IVW_validation.csv');wr(loo,'16_HRT_LOO.csv')
  wr(a,'16_Figure4a_E2_SVMR.csv');wr(b,'16_Figure4b_T_SHBG_MR.csv');wr(c4,'16_Figure4c_MRClust_assignments.csv');wr(h,'16_Figure5_HRT_MR.csv')
  # Original Step14 paired comparisons remain fixed membership, not primary replacement results.
  for(nm in c('14_full_all_methods_paired_CI_corrected.csv','14_fixed_cluster_all_methods_paired_CI_corrected.csv','14_rediscovered_all_methods_comparison_CI_corrected.csv','14_rediscovered_conditional_F_comparison.csv','14_final_cluster_instrument_counts.csv','14_cluster_membership_comparison.csv','14_cluster_seed_stability.csv')) wr(rd(d14,nm),nm)
  # Preserve diagnostics separately with their provenance. Original full affected rows replaced by Step15.
  for(nm in c('SVMR_heterogeneity.csv','SVMR_Egger_intercept.csv','MVMR_diagnostics.csv')) {
    z<-rd(root,'results','full',nm)[action==2L];zz<-rd(d15,'estimates',nm)[action==2L]
    kk<-c('outcome','group_id','action');ak<-unique(affected[,..kk]);z<-z[!key(z,kk)%in%key(ak,kk)];z[,estimate_source:='Step02'];zz[,estimate_source:='Step15'];wr(rbindlist(list(z,zz),fill=TRUE),paste0('16_full_',nm))
    fam<-if(startsWith(nm,'SVMR')) 'svmr' else 'mvmr';wr(rd(root,'results','mrclust_no_bmi','followup',fam,nm),paste0('16_cluster_',nm))
  }
  wr(data.table(file=files,md5=unname(tools::md5sum(files))),'16_input_manifest.csv')
  writeLines(c('Full primary: BMI-unadjusted action2; Step15 replaces affected estimates in both outcomes. Exclusion from MVMR is the chosen common-instrument specification; marginal F is not a general per-SNP MVMR criterion.','All cluster MR is outcome-informed exploratory. Discovery before exclusion of rs630372; two post-SHBG fits not refitted. Do not describe scatter as final-IV rediscovery.','Outlier-corrected estimates conditional on selection; global/outlier p bounds preserved; multivariable distortion p omitted.','Step14 comparisons unchanged for matched membership. Additional 3-exposure MVmedian estimates kept separate.','Conditional F covariance approximations retained. No BMI-inclusive MVMR or new genome-wide discovery.','Cross-stratum Tobit-effect figure requires separate source data.'),file.path(out,'16_reporting_notes.txt'))
  cat('Step16 complete:',out,'\nFull primary rows:',nrow(final),'; replaced:',sum(final$rs630372_excluded),'; additional secondary median:',nrow(extra),'\nMR-PRESSO:',nrow(raw),'raw;',nrow(cor),'corrected;',nrow(so),'outlier records; max t p discrepancy',max(abs(m$p_reconstructed_t-m$pval)),'\nFigure rows:',nrow(a),nrow(b),nrow(c4),nrow(h),'\n')
  print(pair[,.(n=.N, max_relative_OR_change=max(abs(relative_OR_change),na.rm=TRUE), direction_reversals=sum(direction_reversal,na.rm=TRUE), significance_changes=sum(nominal_significance_changed,na.rm=TRUE)),by=comparison_status]);print(cp)
  capture.output(sessionInfo(),file=file.path(out,'16_R_sessionInfo.txt'))
  writeLines('PASS',file.path(out,'16_COMPLETE.txt'))
})
