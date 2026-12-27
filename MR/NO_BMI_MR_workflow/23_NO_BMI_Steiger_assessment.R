# Read-only directionality diagnostic for the final full-set SVMR analyses.
# Run in NO_BMI_MR_workflow. No GWAS, MR refitting or instrument filtering.
local({
  suppressPackageStartupMessages(library(data.table))
  stopifnot(requireNamespace('TwoSampleMR', quietly=TRUE),
            requireNamespace('psych', quietly=TRUE))
  ROOT <- '.'
  if (!dir.exists(ROOT)) stop('Check ROOT')
  INFO_DIR <- file.path(ROOT, '..', 'candidates_info')
  # Optional CSV with exact NO-BMI Tobit N: stratum,hormone,N; optional SNP column
  # hormone codes e/testo. Only supply actual analytic N, not discovery N.
  EXACT_TOBIT_N_FILE <- file.path(ROOT, '23_exact_Tobit_N.csv')
  # Illustrative assumptions, NOT measured disease prevalences. Change if justified.
  PREVALENCE_GRID <- c(0.005, 0.01, 0.02, 0.05, 0.10)
  ALPHA <- 0.05
  out <- file.path(ROOT,'results','steiger_no_bmi',format(Sys.time(),'%Y%m%d_%H%M%S'))
  read <- function(f) {if(!file.exists(f)) stop('Missing: ',f); fread(f,na.strings=c('NA',''),showProgress=FALSE)}
  truth <- function(x) !is.na(x) & toupper(as.character(x))=='TRUE'
  norm <- function(x) {
    x <- trimws(as.character(x)); x <- sub('^X([0-9]+)\\.([0-9]+)_','\\1:\\2_',x,ignore.case=TRUE)
    toupper(sub('^(rs[0-9]+)_[0-9]+$','\\1',x,ignore.case=TRUE))
  }
  chr <- function(x) {x<-sub('^CHR','',toupper(as.character(x))); x<-sub('^0+','',x); x[x=='23']<-'X'; x}
  key <- function(d,cols) do.call(paste,c(as.list(d[,..cols]),sep='\034'))
  same <- function(a,b) all(is.finite(a)&is.finite(b)&abs(a-b)<=1e-10*pmax(1,abs(a),abs(b)))
  d <- read(file.path(ROOT,'prepared','full','SVMR_harmonised_all_actions.csv'))
  d <- d[action==2L & truth(keep)]
  stopifnot(nrow(d)==835L, sum(d$SNP=='rs630372' & d$stratum=='post' & d$hormone=='shbg')==2L)
  d <- d[!(SNP=='rs630372' & stratum=='post' & hormone=='shbg')]
  kk <- c('outcome','group_id','action','SNP','hormone')
  stopifnot(nrow(d)==833L, !anyDuplicated(key(d,kk)), uniqueN(d[,.(outcome,group_id)])==24L)
  a <- read(file.path(ROOT,'independent_replacement_audit.csv'))
  a <- a[analysis_set=='full_SVMR' & action==2L]
  stopifnot(!anyDuplicated(key(a,kk)))
  j <- match(key(d,kk),key(a,kk));stopifnot(!anyNA(j),same(d$exposure_beta,a$new_beta[j]),same(d$exposure_se,a$new_se[j]))
  d[,raw_id:=a$raw_id[j]]
  stopifnot(all(is.finite(d$exposure_beta)),all(d$exposure_se>0),all(d$outcome_se>0),all(is.finite(d$outcome_beta_aligned)))
  d[,`:=`(N_exposure=NA_real_,N_source=NA_character_)]
  st_file <- c(post='postmp',peri='perimp',pre='premp',hrt='hrt')
  h_file <- c(e='e2',testo='testo')
  exact <- if(file.exists(EXACT_TOBIT_N_FILE)) read(EXACT_TOBIT_N_FILE) else NULL
  if(!is.null(exact)) {
    stopifnot(all(c('stratum','hormone','N') %in% names(exact)))
    if('SNP' %in% names(exact)) exact[,SNP:=norm(SNP)]
    ek <- c('stratum','hormone',if('SNP' %in% names(exact)) 'SNP')
    stopifnot(!anyDuplicated(key(exact,ek)),all(is.finite(exact$N)&exact$N>3))
  }
  for(st in names(st_file)) for(h in c('e','testo','shbg')) {
    ix <- which(d$stratum==st & d$hormone==h); v <- d[ix]
    if(h=='shbg') {
      r <- read(file.path(ROOT,'regression_results',paste0(st,'_shbg_linear_from_testo_raw.txt')))
      stopifnot(!anyDuplicated(r$snp_id),'n_used' %in% names(r))
      j <- match(v$raw_id,r$snp_id);stopifnot(!anyNA(j))
      d[ix,`:=`(N_exposure=r$n_used[j],N_source='NO_BMI_SHBG_n_used')]
    } else {
      if(!is.null(exact)) {
        k <- if('SNP' %in% names(exact)) c('stratum','hormone','SNP') else c('stratum','hormone')
        vv <- copy(v);vv[,SNP:=norm(SNP)]
        j <- match(key(vv,k),key(exact,k))
        ok <- !is.na(j)
        if(any(ok)) d[ix[ok],`:=`(N_exposure=exact$N[j[ok]],N_source='Exact_NO_BMI_Tobit_N')]
      }
      missing <- ix[is.na(d$N_exposure[ix])]
      if(length(missing)) {
        # Original metadata N is a provisional proxy, not verified Tobit N.
        f <- file.path(INFO_DIR,paste0('candidates_info_',h_file[[h]],'_',st_file[[st]],'.txt'))
        m <- read(f);stopifnot(ncol(m)==7L);setnames(m,c('CHR','POS','ID','EA','OA','EAF','N'))
        m[,`:=`(ID=norm(ID),CHR=chr(CHR),EA=toupper(EA),OA=toupper(OA))]
        for(i in missing) {
          q <- d[i]; ea <- toupper(q$reference_effect_allele); oa <- toupper(q$reference_other_allele)
          hit <- m[ID==norm(q$SNP) & CHR==chr(q$chr) & POS==q$pos & ((EA==ea & OA==oa)|(EA==oa & OA==ea))]
          ns <- unique(hit$N)
          if(length(ns)==1L && is.finite(ns) && ns>3) d[i,`:=`(N_exposure=ns,N_source='Original_metadata_N_PROVISIONAL')]
        }
      }
    }
  }
  # Known sample totals for the two original outcome summary datasets.
  d[,`:=`(ncase=ifelse(outcome=='mixed',17278,8758),ncontrol=ifelse(outcome=='mixed',289180,46126))]
  stopifnot(all(d$outcome %in% c('mixed','type1')))
  d[,F_exposure:=(exposure_beta/exposure_se)^2]
  d[,R2_exposure:=F_exposure/(N_exposure-2+F_exposure)]
  # Wald-based exposure R2 approximation (not literal Tobit latent-trait R2).
  # TwoSampleMR get_r_from_lor handles binary outcome and case/control ascertainment.
  # Use the package's effective sample-size convention and Steiger test.
  d[,N_eff_outcome:=TwoSampleMR::effective_n(ncase,ncontrol)]
  d[,evaluable:=is.finite(R2_exposure)&R2_exposure>=0&R2_exposure<1&is.finite(N_exposure)&N_exposure>3&is.finite(outcome_eaf_aligned)&outcome_eaf_aligned>0&outcome_eaf_aligned<1]
  res <- rbindlist(lapply(PREVALENCE_GRID,function(K) {
    x <- copy(d); x[,`:=`(prevalence_assumed=K,R2_outcome=NA_real_,steiger_dir=NA,steiger_pval=NA_real_)]
    i <- which(x$evaluable)
    if(length(i)) {
      y <- x[i]
      ry <- TwoSampleMR::get_r_from_lor(y$outcome_beta_aligned,y$outcome_eaf_aligned,y$ncase,y$ncontrol,prevalence=K)^2
      x[i,R2_outcome:=ry]
      i <- i[is.finite(ry)&ry>=0&ry<1]
      if(length(i)) {
        z <- x[i]
        tst <- psych::r.test(n=z$N_exposure,n2=z$N_eff_outcome,r12=sqrt(z$R2_exposure),r34=sqrt(z$R2_outcome))
        x[i,`:=`(steiger_dir=R2_exposure>R2_outcome,steiger_pval=2*pnorm(-abs(tst$z)))]
      }
    }
    x[,reverse_evidence:=!steiger_dir & steiger_pval<ALPHA]
    x
  }))
  sumry <- res[,.(n_final=.N,n_evaluable=sum(!is.na(steiger_pval)),n_provisional_N=sum(N_source=='Original_metadata_N_PROVISIONAL',na.rm=TRUE),n_forward=sum(steiger_dir %in% TRUE),n_reverse=sum(steiger_dir %in% FALSE),n_reverse_p_lt_005=sum(reverse_evidence %in% TRUE)),by=.(outcome,stratum,hormone,prevalence_assumed)]
  per <- res[,.(N_exposure=N_exposure[1],N_source=N_source[1],n_evaluable=sum(!is.na(steiger_pval)),n_forward=sum(steiger_dir %in% TRUE),n_reverse=sum(steiger_dir %in% FALSE),n_reverse_p_lt_005=sum(reverse_evidence %in% TRUE),min_steiger_p=if(all(is.na(steiger_pval))) NA_real_ else min(steiger_pval,na.rm=TRUE)),by=.(outcome,group_id,stratum,hormone,SNP)]
  per[,directionality_status:=fifelse(n_evaluable!=length(PREVALENCE_GRID),'Not fully assessed',fifelse(n_reverse_p_lt_005==length(PREVALENCE_GRID),'Reverse evidence at all assumed prevalences',fifelse(n_reverse_p_lt_005>0,'Reverse evidence depends on prevalence',fifelse(n_reverse==0,'Forward throughout','No significant reverse evidence'))))]
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  fwrite(res,file.path(out,'23_Steiger_per_SNP_prevalence_grid.csv'),na='NA')
  fwrite(sumry,file.path(out,'23_Steiger_summary.csv'),na='NA')
  fwrite(per,file.path(out,'23_Steiger_S4_status.csv'),na='NA')
  fwrite(res[steiger_dir %in% FALSE | is.na(steiger_pval)],file.path(out,'23_Steiger_reverse_or_unassessed.csv'),na='NA')
  writeLines(c('Diagnostic only; no IV exclusions, no MR refits; 833 final SVMR SNP-outcome records.', 'Exposure R2 uses F/(N-2+F); approximation especially for censored Tobit traits.', 'Original metadata N is provisional for Tobit unless exact NO-BMI N is supplied.', 'Outcome R2 uses TwoSampleMR get_r_from_lor; prevalence grid is illustrative; not an estimated disease prevalence.', 'Steiger P is two-sided; reverse evidence is nominal P<0.05 with reverse direction, not a filtering criterion.', 'Use only verified N and a justified prevalence assumption for definitive reporting.',paste('TwoSampleMR',packageVersion('TwoSampleMR'))),file.path(out,'23_README.txt'))
  print(sumry[,.(n_final=sum(n_final),n_evaluable=sum(n_evaluable),n_forward=sum(n_forward),n_reverse=sum(n_reverse),n_reverse_p_lt_005=sum(n_reverse_p_lt_005)),by=.(outcome,prevalence_assumed)])
  print(per[directionality_status!='Forward throughout'])
  print(unique(d[,.(stratum,hormone,N_source,N_exposure)]))
  cat('\nOutputs: ',out,'\n',sep='')
})
