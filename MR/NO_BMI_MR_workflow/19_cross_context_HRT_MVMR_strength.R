#!/usr/bin/env Rscript
# Step 19: cross-context instrument-strength feasibility, not causal estimation.
# Run in NO_BMI_MR_workflow after Step 18 v2. Requires data.table and MVMR.
local({
  suppressPackageStartupMessages(library(data.table))
  if (!requireNamespace('MVMR', quietly=TRUE)) stop('Install the MVMR R package first.')
  ROOT <- normalizePath(getwd(), mustWork=TRUE)
  STEP18_DIR <- NULL # set exact results/cross_stratum_Ztests/<timestamp> if multiple runs
  CLUMP_DIR <- file.path(ROOT, '..', 'clumped_snps')
  INFO_DIR <- file.path(ROOT, '..', 'candidates_info')
  BASELINE_FILE <- file.path(ROOT,'baseline','SVMR_harmonised_all_actions.csv')
  # Optional verified jointly LD-clumped list, CSV hormone,SNP (testo/shbg).
  # Must contain BOTH hormones and be a subset of the original post/HRT union.
  # Without it, the union diagnostics are PRELIMINARY (cross-stratum LD not verified).
  JOINT_CLUMP_FILE <- NULL
  THRESHOLD <- 10
  if(is.null(STEP18_DIR)) {
    dirs <- list.dirs(file.path(ROOT,'results','cross_stratum_Ztests'),recursive=FALSE,full.names=TRUE)
    dirs <- dirs[file.exists(file.path(dirs,'18_aligned_GWAS_effects.csv')) &
                   file.exists(file.path(dirs,'18_analysis_notes.txt'))]
    if(length(dirs)!=1L) stop('Set STEP18_DIR explicitly; found ',length(dirs),' completed Step 18 directories.')
    STEP18_DIR <- dirs[1]
  }
  read <- function(f) {if(!file.exists(f)) stop('Missing input: ',f);fread(f)}
  need <- function(d,cols,tag) {if(!all(cols %in% names(d))) stop(tag,': missing ',paste(setdiff(cols,names(d)),collapse=', '))}
  norm <- function(x) {
    x<-trimws(as.character(x));x<-sub('^X([0-9]+)\\.([0-9]+)_','\\1:\\2_',x,ignore.case=TRUE)
    x<-sub('^(rs[0-9]+)_[0-9]+$','\\1',x,ignore.case=TRUE);toupper(x)
  }
  out <- file.path(ROOT,'results','cross_context_HRT_MVMR',format(Sys.time(),'%Y%m%d_%H%M%S'))
  if(dir.exists(out)) stop('Output already exists: ',out)
  dir.create(out,recursive=TRUE)
  write <- function(x,n) fwrite(x,file.path(out,n),na='NA')
  a <- read(file.path(STEP18_DIR,'18_aligned_GWAS_effects.csv'))
  need(a,c('specification','hormone','stratum','SNP','effect_allele','other_allele','beta','se','status'),'Step18')
  a[,SNP:=norm(SNP)]
  a <- a[hormone %in% c('testo','shbg') & stratum %in% c('post','hrt')]
  if(anyDuplicated(a[,.(specification,hormone,stratum,SNP)])) stop('Duplicate Step18 associations')
  if(!setequal(unique(a$specification),c('BMI','NO_BMI'))) stop('Both BMI specifications required.')
  hs <- c('testo','shbg'); stnames <- c(post='postmp',hrt='hrt')
  leads <- rbindlist(lapply(hs,function(h) rbindlist(lapply(names(stnames),function(st) {
    f<-file.path(CLUMP_DIR,paste0(stnames[[st]],'_',h,'_clumped.txt'))
    d<-read(f);need(d,'ID',f)
    # Retain original IDs for external clumping. Match Step18's normalised IDs.
    data.table(hormone=h,stratum=st,SNP=norm(d$ID),original_ID=as.character(d$ID))
  }))))
  if(anyNA(leads$SNP)||any(!nzchar(leads$SNP))) stop('Invalid lead SNP ID')
  leads <- unique(leads)
  write(leads,'19_original_lead_lists.csv')
  # Resolve chromosome from original candidate metadata, not outcome availability.
  meta <- rbindlist(lapply(hs,function(h) rbindlist(lapply(names(stnames),function(st) {
    f<-file.path(INFO_DIR,paste0('candidates_info_',h,'_',stnames[[st]],'.txt'))
    d<-read(f);if(ncol(d)!=7L) stop('Unexpected metadata schema: ',f)
    setnames(d,c('CHR','POS','SNP','EA','OA','EAF','N'))
    d[,.(hormone=h,SNP=norm(SNP),chr=sub('^CHR','',toupper(as.character(CHR))),pos=as.character(POS))]
  }))))
  meta[chr=='23',chr:='X'];meta<-unique(meta)
  u <- unique(leads[,.(hormone,SNP)])
  m <- merge(u,meta,by=c('hormone','SNP'),all.x=TRUE)
  if(anyDuplicated(m[,.(hormone,SNP)])) stop('Inconsistent candidate chromosome/position; inspect metadata.')
  if(anyNA(m$chr)||anyNA(m$pos)) {write(m[is.na(chr)|is.na(pos)],'19_missing_metadata.csv');stop('Missing candidate metadata')}
  m[,autosomal:=chr %in% as.character(1:22)]
  write(m,'19_union_inventory.csv')
  print(m[,.(n_union=.N,n_autosomal=sum(autosomal)),by=hormone])
  sets <- list(original_union=m[autosomal==TRUE,.(hormone,SNP)])
  if(file.exists(BASELINE_FILE)) {
    b<-read(BASELINE_FILE);need(b,c('outcome','action','hormone','stratum','SNP'),'archived SVMR')
    # Historical outcome-matched inventory (including action-1 rows not kept).
    # Not an LD clump and not identical to original lead lists.
    b<-unique(b[outcome=='mixed' & action==1 & hormone %in% hs & stratum %in% c('post','hrt'),.(hormone,SNP=norm(SNP))])
    sets[['archived_outcome_matched']]<-b
  }
  if(!is.null(JOINT_CLUMP_FILE)) {
    k<-read(JOINT_CLUMP_FILE);need(k,c('hormone','SNP'),'joint clump list');k<-unique(k[,.(hormone,SNP=norm(SNP))])
    if(!setequal(unique(k$hormone),hs)||nrow(fsetdiff(k,sets$original_union))) stop('Joint clump list must be a subset of the autosomal union for both hormones.')
    sets[['joint_LD_clumped']]<-k
  }
  # All exposure associations are aligned to a shared allele by Step18.
  # Same reference allele must be used in both strata; no outcome harmonisation needed here.
  paired<-dcast(a,specification+hormone+SNP~stratum,value.var=c('beta','se','effect_allele','other_allele','status'))
  paired[,valid:=!is.na(status_post)&!is.na(status_hrt)&status_post=='ok'&status_hrt=='ok' &
           !is.na(effect_allele_post)&!is.na(effect_allele_hrt)&effect_allele_post==effect_allele_hrt &
           !is.na(other_allele_post)&!is.na(other_allele_hrt)&other_allele_post==other_allele_hrt &
           is.finite(beta_post)&is.finite(beta_hrt)&is.finite(se_post)&is.finite(se_hrt)&se_post>0&se_hrt>0]
  # Produce clumping priorities from BMI-adjusted refined estimates ONLY as a fixed,
  # outcome-independent ranking; not a new significance screen. Use original discovery
  # p values instead if available and desired. Export log P to avoid underflow.
  p<-merge(sets$original_union,paired[specification=='BMI'],by=c('hormone','SNP'),all.x=TRUE)
  if(anyNA(p$valid)||any(!p$valid)) {write(p[is.na(valid)|!valid],'19_invalid_union_associations.csv');stop('Incomplete BMI union associations')}
  p[,logP:=pmin(log(2)+pnorm(-abs(beta_post/se_post),log.p=TRUE),log(2)+pnorm(-abs(beta_hrt/se_hrt),log.p=TRUE))]
  p[,P:=pmax(exp(logP),.Machine$double.xmin)]
  write(p[,.(hormone,SNP,P,logP)],'19_joint_clump_priorities.csv')
  for(h in hs) {
    # ID column uses normalised IDs; reference IDs must be matched explicitly (case-sensitive).
    fwrite(p[hormone==h,.(ID=SNP,P)],file.path(out,paste0('19_clump_',h,'.tsv')),sep='\t')
  }
  results<-list();inputs<-list();errors<-list();ver<-as.character(utils::packageVersion('MVMR'))
  # Exact transparent OLS-through-origin diagnostic corresponding to the classic
  # strength_mvmr formulation with zero covariance and denominator L-1 for K=2.
  # The installed MVMR package output is the principal result; versions may differ.
  manual_F<-function(x,y,sx,sy) {k<-sum(x*y)/sum(y*y);sum((x-k*y)^2/(sx^2+k^2*sy^2))/(length(x)-1)}
  for(setname in names(sets)) for(h in hs) for(sp in c('BMI','NO_BMI')) {
    ids<-sets[[setname]][hormone==h]
    d<-merge(ids,paired[hormone==h & specification==sp],by=c('hormone','SNP'),all.x=TRUE)
    if(anyNA(d$valid)||any(!d$valid)) {write(d[is.na(valid)|!valid],paste0('19_invalid_',setname,'_',h,'_',sp,'.csv'));stop('Incomplete aligned associations: ',setname,'/',h,'/',sp)}
    for(mode in c('all','without_CYP3A7')) {
      present <- 'RS45446698' %in% d$SNP
      q<-if(mode=='all') copy(d) else d[SNP!='RS45446698']
      if(mode!='all' && !present) next
      n<-nrow(q); if(n<=2L) stop('Too few SNPs: ',setname,'/',h,'/',sp)
      X<-as.matrix(q[,.(beta_post,beta_hrt)]); SE<-as.matrix(q[,.(se_post,se_hrt)])
      colnames(X)<-colnames(SE)<-c('post','hrt')
      # BYG/seBYG are required by format_mvmr but are UNUSED by strength_mvmr.
      # Deliberately synthetic placeholders: NO outcome effects or MR fit is used.
      f<-tryCatch({
        fmt<-MVMR::format_mvmr(BXGs=X,BYG=rep(0,n),seBXGs=SE,seBYG=rep(1,n),RSID=q$SNP)
        z<-MVMR::strength_mvmr(fmt,gencov=0)
        v<-as.numeric(unlist(z,use.names=FALSE));if(length(v)!=2L||any(!is.finite(v))) stop('Unexpected strength_mvmr output')
        v
      },error=function(e){errors[[length(errors)+1L]]<<-data.table(set=setname,hormone=h,specification=sp,mode=mode,error=conditionMessage(e));c(NA_real_,NA_real_)})
      # Pearson correlation on post-increasing orientation; cosine similarity
      # through origin is invariant to simultaneous allele flips.
      s<-ifelse(X[,1]<0,-1,1); xo<-X*s
      cos<-sum(X[,1]*X[,2])/sqrt(sum(X[,1]^2)*sum(X[,2]^2))
      man<-c(manual_F(X[,1],X[,2],SE[,1],SE[,2]),manual_F(X[,2],X[,1],SE[,2],SE[,1]))
      results[[length(results)+1L]]<-data.table(set=setname,hormone=h,specification=sp,mode=mode,n=n,CYP3A7_present=present && mode=='all',
        exposure=c('post','hrt'),conditional_F=f,manual_F_Lminus1=man,marginal_mean_F=colMeans((X/SE)^2),
        cosine_similarity=cos,pearson_post_increasing=cor(xo[,1],xo[,2]),condition_number=kappa(X,exact=TRUE),
        both_F_ge_10=all(is.finite(f))&&all(f>=THRESHOLD),joint_LD_verified=setname=='joint_LD_clumped',MVMR_version=ver)
      q[,`:=`(set=setname,mode=mode)];inputs[[length(inputs)+1L]]<-q
    }
  }
  ans<-rbindlist(results);write(ans,'19_conditional_strength.csv');write(rbindlist(inputs),'19_exact_exposure_inputs.csv')
  if(length(errors)) write(rbindlist(errors),'19_errors.csv')
  print(ans[,.(set,hormone,specification,mode,n,exposure,conditional_F,both_F_ge_10,joint_LD_verified)])
  # Optional scatterplot: genetic associations in two contexts; NOT MR scatterplots.
  if(requireNamespace('ggplot2',quietly=TRUE)) {
    library(ggplot2)
    q<-rbindlist(inputs)[set=='original_union' & mode=='all']
    q[,orient:=ifelse(beta_post<0,-1,1)];q[,`:=`(x=beta_post*orient,y=beta_hrt*orient,CYP3A7=SNP=='RS45446698')]
    for(h in hs) {
      p<-ggplot(q[hormone==h],aes(x,y))+geom_hline(yintercept=0,colour='grey75')+geom_abline(slope=1,intercept=0,linetype=2,colour='grey65')+
        geom_segment(aes(x=x-se_post,xend=x+se_post,yend=y),colour='grey80',linewidth=.3)+geom_segment(aes(xend=x,y=y-se_hrt,yend=y+se_hrt),colour='grey80',linewidth=.3)+
        geom_point(aes(colour=CYP3A7),size=1.8)+scale_colour_manual(values=c('FALSE'='#224e58','TRUE'='#D76A45'))+facet_wrap(~specification)+
        labs(title=if(h=='testo') 'Testosterone' else 'SHBG',x='Genetic effect in postmenopausal non-users',y='Genetic effect in HRT current-users',caption='Original lead union; not jointly LD-clumped. Points oriented to postmenopausal-increasing allele. Error bars: ±1 SE.')+theme_bw(base_size=10)+theme(legend.position='none')
      ggsave(file.path(out,paste0('19_cross_context_',h,'.pdf')),p,width=8,height=4.1)
    }
  }
  writeLines(c('Feasibility/strength only. No MR effect estimates. No outcome effects used.',
    'Post and HRT exposure GWAS groups are disjoint by design; zero SNP-exposure estimation covariance is an approximation, not a proven fact.',
    'Original union and archived outcome-matched sets are preliminary because cross-stratum LD is not verified. A jointly LD-clumped manifest is required for a final independent-instrument assessment.',
    'Archived outcome-matched inventory includes action-1 rows irrespective of keep; not identical to historical master-clump list or current final MR instruments.',
    'Clumping priorities are minimum BMI-adjusted refined association P, fixed across specifications; not a discovery threshold.',
    'CYP3A7 deletion is skipped when rs45446698 is absent; neighbouring proxies may remain.',
    'F >= 10 is a heuristic, not proof of identification or validity. Cross-context coefficients cannot identify HRT treatment effect or effect modification with unstratified EC GWAS.',
    'SHBG regression sample comparability across BMI specifications remains to be confirmed.',
    paste('MVMR version:',ver),paste('Step18 source:',normalizePath(STEP18_DIR))),file.path(out,'19_notes.txt'))
  if(length(errors)) stop('Some strength calculations failed; inspect 19_errors.csv in ',out)
  cat('Completed:',out,'\n')
})
