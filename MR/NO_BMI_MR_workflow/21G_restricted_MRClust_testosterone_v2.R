#!/usr/bin/env Rscript
# Fixed premenopausal instrument set, overall EC, BMI-unadjusted testosterone.
# Run from NO_BMI_MR_workflow. Existing discovery results are never overwritten.
# Requires data.table and the same mrclust version as Step 07 (0.1.0).
# Uses verified Step 18 aligned estimates already exported in its pairwise table.
local({
  suppressPackageStartupMessages(library(data.table))
  if (!requireNamespace('mrclust', quietly=TRUE)) stop('Use the mrclust package from Step 07.')
  ASSIGNMENTS <- NULL # set exact path if autodetection fails
  STEP18_FILE <- NULL # path to 18_all_pairwise_Ztests_NO_BMI.csv
  RUN_PRE_POST_PAIR <- TRUE # additional pairwise sensitivity; same SNPs within pair
  SEEDS <- c(20261206L, 20261207L:20261216L) # first seed is the designated display fit
  MIN_F <- 10
  POSTERIOR <- 0.80
  MIN_MEMBERS <- 4L
  ROOT <- normalizePath(getwd(), mustWork=TRUE)
  resolve <- function(x, candidates, what) {
    if (!is.null(x)) {if (!file.exists(x)) stop('Missing ',what,': ',x); return(normalizePath(x))}
    candidates <- unique(candidates[file.exists(candidates)])
    if (length(candidates)!=1L) stop('Set ',what,' explicitly. Candidates: ',paste(candidates,collapse='; '))
    normalizePath(candidates)
  }
  ASSIGNMENTS <- resolve(ASSIGNMENTS,c(file.path(ROOT,'results/mrclust_no_bmi/discovery/mrclust_all_SNP_assignments.csv'),
    file.path(ROOT,'mrclust_all_SNP_assignments(2).csv'), file.path(ROOT,'mrclust_all_SNP_assignments.csv')),'ASSIGNMENTS')
  step18_dirs <- list.dirs(file.path(ROOT,'results/cross_stratum_Ztests'),recursive=FALSE,full.names=TRUE)
  STEP18_FILE <- resolve(STEP18_FILE,c(file.path(step18_dirs,'18_all_pairwise_Ztests_NO_BMI.csv'),
    file.path(ROOT,'18_all_pairwise_Ztests_NO_BMI.csv')),'STEP18_FILE')
  need <- function(d,cols,tag) if(length(setdiff(cols,names(d)))) stop(tag,' missing: ',paste(setdiff(cols,names(d)),collapse=', '))
  norm <- function(x) toupper(trimws(as.character(x)))
  is_sub <- function(x) !tolower(as.character(x)) %in% c('null','junk')
  same <- function(x,y,tol=1e-10) all(is.finite(x)&is.finite(y)&abs(x-y)<=tol*pmax(1,abs(x),abs(y)))
  a <- fread(ASSIGNMENTS, colClasses=list(character=c('SNP','chr','cluster_class')), na.strings=c('NA',''))
  need(a,c('outcome','stratum','hormone','SNP','chr','pos','action','reference_effect_allele','reference_other_allele',
    'exposure_beta','exposure_se','outcome_beta_aligned','outcome_se','cluster_class','probability','cluster_mean'),'assignments')
  p <- a[outcome=='mixed' & stratum=='pre' & hormone=='testo' & action==2]
  if(nrow(p)!=30L || anyDuplicated(p$SNP)) stop('Expected 30 unique overall-EC premenopausal Step 07 SNPs.')
  p[, key:=norm(SNP)]
  if(anyDuplicated(p$key)) stop('Duplicate normalised premenopausal SNPs')
  p[, `:=`(reference_effect_allele=norm(reference_effect_allele),reference_other_allele=norm(reference_other_allele))]
  if(anyNA(p$reference_effect_allele)||anyNA(p$reference_other_allele)||any(p$reference_effect_allele==p$reference_other_allele)) stop('Invalid reference allele pairs')
  p[, original_high_negative:=is_sub(cluster_class) & cluster_mean<0 & probability>=POSTERIOR]
  if(sum(p$original_high_negative)!=6L) stop('Expected six original high-confidence negative members; check source version.')
  t <- fread(STEP18_FILE,na.strings=c('NA',''))
  need(t,c('specification','hormone','SNP','contrast','effect_allele','beta_nonHRT','se_nonHRT'),'Step18 pairwise table')
  t <- t[specification=='NO_BMI' & hormone=='testo' & contrast %in% c('pre','peri','post')]
  t[, key:=norm(SNP)]
  # Resolve the external SNP list before data.table evaluation: Step18 has a p column.
  pre_iv_keys <- p$key
  t <- t[key %in% pre_iv_keys, .(key,stratum=as.character(contrast),ea18=norm(effect_allele),beta18=beta_nonHRT,se18=se_nonHRT)]
  if(anyDuplicated(t[,.(key,stratum)])) stop('Duplicated Step18 SNP-stratum rows')
  if(nrow(t)!=90L) stop('Expected 90 SNP-stratum rows in Step18. Do not silently drop missing data.')
  if(any(t[,uniqueN(ea18),by=key]$V1!=1L)) stop('Step18 effect allele changes between strata')
  # The pairwise export has only one effect allele. Step18 harmonised full allele pairs
  # using candidate metadata before export. Reorient against the original pre-MR alleles;
  # exact numerical replay of the pre estimates below is an additional provenance check.
  ref <- p[,.(key,SNP,chr,pos,reference_effect_allele,reference_other_allele,
    original_cluster=cluster_class,original_probability=probability,original_mean=cluster_mean,
    original_high_negative,original_bx=exposure_beta,original_bxse=exposure_se,
    by=outcome_beta_aligned,byse=outcome_se)]
  d <- merge(t,ref,by='key',all.x=TRUE,sort=FALSE)
  d[, flip:=fifelse(ea18==reference_effect_allele,1L,fifelse(ea18==reference_other_allele,-1L,NA_integer_))]
  if(anyNA(d$flip)) stop('Unmatched Step18 effect allele')
  d[, `:=`(bx=beta18*flip,bxse=se18)]
  if(any(!is.finite(d$bx)|!is.finite(d$bxse)|d$bxse<=0|!is.finite(d$by)|!is.finite(d$byse)|d$byse<=0)) stop('Invalid association estimates')
  if(!same(d[stratum=='pre',bx],d[stratum=='pre',original_bx]) || !same(d[stratum=='pre',bxse],d[stratum=='pre',original_bxse])) stop('Step18 premenopausal estimates do not reproduce the original MR-Clust inputs.')
  d[, F_stat:=(bx/bxse)^2]
  d[, strong:=is.finite(F_stat)&F_stat>MIN_F&abs(bx)>0]
  d[, `:=`(ratio=ifelse(bx!=0,by/bx,NA_real_),ratio_se=ifelse(bx!=0,byse/abs(bx),NA_real_))]
  strong_all <- d[,.(keep_all=all(strong),keep_pre_post=all(strong[stratum %in% c('pre','post')])),by=key]
  d <- merge(d,strong_all,by='key',sort=FALSE)
  setorder(d,SNP,stratum)
  out <- file.path(ROOT,'results','mrclust_restricted',format(Sys.time(),'%Y%m%d_%H%M%S'))
  if(dir.exists(out)) stop('Refusing to overwrite ',out)
  dir.create(out,recursive=TRUE)
  write <- function(x,f) fwrite(x,file.path(out,f),na='NA')
  write(d,'21G_association_and_strength_audit.csv')
  write(d[strong==FALSE],'21G_weak_associations.csv')
  counts <- d[,.(n_available=.N,n_F_gt_10=sum(strong),min_F=min(F_stat),
    n_common_all=sum(keep_all),n_common_pre_post=sum(keep_pre_post),
    n_original_negative_common=sum(original_high_negative&keep_all)),by=stratum]
  write(counts,'21G_input_counts.csv');print(counts)
  # Full premenopausal input refit checks the original input under the designated new seed.
  # Common-3 primary comparison includes identical SNPs in each of the three strata.
  # Optional pair uses a less restrictive common set for the pre/post contrast alone.
  specs <- list(pre_full=list(strata='pre',keys=p$key),
                common3=list(strata=c('pre','peri','post'),keys=strong_all[keep_all==TRUE,key]))
  if(RUN_PRE_POST_PAIR) specs$common_pre_post <- list(strata=c('pre','post'),keys=strong_all[keep_pre_post==TRUE,key])
  if(any(lengths(lapply(specs,`[[`,'keys'))<MIN_MEMBERS)) stop('Insufficient instruments for a planned fit')
  result <- list(); summaries <- list(); fits <- list(); logs <- list()
  for(sp in names(specs)) for(st in specs[[sp]]$strata) for(seed in SEEDS) {
    q <- copy(d[stratum==st & key %in% specs[[sp]]$keys]);setorder(q,SNP)
    if(nrow(q)!=length(specs[[sp]]$keys)||anyDuplicated(q$SNP)||any(!is.finite(q$ratio)|!is.finite(q$ratio_se)|q$ratio_se<=0)) stop('Invalid fixed-set fit input')
    label <- paste(sp,st,seed,sep='_');cat('Fit:',label,'n=',nrow(q),'\n')
    set.seed(seed);warn <- character();err <- NULL
    fit <- withCallingHandlers(tryCatch(mrclust::mr_clust_em(theta=q$ratio,theta_se=q$ratio_se,
      bx=q$bx,by=q$by,bxse=q$bxse,byse=q$byse,obs_names=q$SNP,trait_search=FALSE,plot_results=NULL),
      error=function(e){err<<-conditionMessage(e);NULL}),warning=function(w){warn<<-c(warn,conditionMessage(w));invokeRestart('muffleWarning')})
    logs[[label]] <- data.table(specification=sp,stratum=st,seed=seed,n_input=nrow(q),status=if(is.null(fit)) 'error' else 'ok',
      error=if(is.null(err)) '' else err,warnings=paste(unique(warn),collapse=' | '))
    if(is.null(fit)) next
    b <- as.data.table(fit$results$best)
    need(b,c('observation','cluster_class','probability','cluster_mean'),'mrclust results$best')
    b <- b[,.(SNP=as.character(observation),cluster=as.character(cluster_class),posterior=as.numeric(probability),mean=as.numeric(cluster_mean))]
    if(anyDuplicated(b$SNP)||!setequal(b$SNP,q$SNP)||anyNA(b$cluster)||any(!is.finite(b$posterior)|b$posterior<0|b$posterior>1)) stop('Unexpected MR-Clust assignment schema')
    b <- merge(q,b,by='SNP',sort=FALSE)
    b[, `:=`(specification=sp,seed=seed,substantive=is_sub(cluster),high_confidence=posterior>=POSTERIOR)]
    b[, n_high:=sum(high_confidence),by=cluster]
    b[, eligible:=substantive & n_high>=MIN_MEMBERS]
    b[, report_class:=fifelse(!substantive,cluster,fifelse(!eligible,'Small substantive',fifelse(mean<0,'Negative','Positive')))]
    b[, high_eligible_negative:=eligible & mean<0 & high_confidence]
    result[[label]] <- b
    summaries[[label]] <- b[,.(n_assigned=.N,n_high=sum(high_confidence),
      cluster_mean=if(all(substantive)) mean[1L] else NA_real_,
      eligible=all(eligible),n_original_negative=sum(original_high_negative),
      n_original_negative_high=sum(original_high_negative & high_confidence),
      members=paste(SNP[high_confidence],collapse=';')),
      by=.(specification,stratum,seed,cluster,report_class)]
    fits[[label]] <- fit
  }
  log <- rbindlist(logs);write(log,'21G_fit_status.csv')
  if(!length(result)) stop('No successful fits; see 21G_fit_status.csv')
  res <- rbindlist(result,use.names=TRUE,fill=TRUE);sm <- rbindlist(summaries,use.names=TRUE,fill=TRUE)
  write(res,'21G_all_seed_assignments.csv');write(sm,'21G_all_seed_cluster_summary.csv')
  primary <- res[seed==SEEDS[1L]];write(primary,'21G_primary_assignments.csv')
  write(sm[seed==SEEDS[1L]],'21G_primary_cluster_summary.csv')
  overview <- res[,.(n_input=.N,n_eligible_positive=uniqueN(cluster[eligible & mean>0]),
      n_eligible_negative=uniqueN(cluster[eligible & mean<0]),n_original_negative=sum(original_high_negative),
      n_original_negative_high_eligible_negative=sum(original_high_negative & high_eligible_negative)),
      by=.(specification,stratum,seed)]
  write(overview,'21G_fit_overview_all_seeds.csv')
  stab <- overview[,.(n_success=.N,n_with_negative=sum(n_eligible_negative>0),
    fraction_with_negative=mean(n_eligible_negative>0),
    n_with_all_original_negative_high=sum(n_original_negative_high_eligible_negative==n_original_negative & n_original_negative>0)),by=.(specification,stratum)]
  stab[, n_planned:=length(SEEDS)]
  write(stab,'21G_initialisation_stability.csv')
  write(res[original_high_negative==TRUE,.(specification,stratum,seed,SNP,bx,bxse,by,byse,F_stat,ratio,ratio_se,cluster,mean,posterior,report_class,high_eligible_negative)],'21G_original_negative_SNP_tracking.csv')
  saveRDS(fits,file.path(out,'21G_fit_objects.rds'))
  write(data.table(path=c(ASSIGNMENTS,STEP18_FILE),md5=unname(tools::md5sum(c(ASSIGNMENTS,STEP18_FILE)))),'21G_input_checksums.csv')
  writeLines(capture.output(sessionInfo()),file.path(out,'R_sessionInfo.txt'))
  writeLines(c('Overall EC only. Original pre instrument set remains fixed; no new LD pruning or proxy substitutions.',
    'The three-stratum set requires F > 10 in all three strata; optional pre/post set requires F > 10 in both.',
    'The original pre-SNP clumping is reused; validity of LD independence in each stratum is not newly established.',
    'MR-Clust uses first-order ratio SE, same defaults as Step07, posterior >=0.80 and >=4 high-confidence members.',
    paste('Designated display seed:',SEEDS[1L]),'Other seeds assess optimisation only, not sampling uncertainty.',
    'All fits are exploratory; no cluster-specific confirmatory MR or stage-specific causal contrast.',
    'The same unstratified EC associations are used within every set. Exposure precision and point estimates change together.',
    'No selection based on MR results; the six original negative SNPs are tracked, not used as a filter.'),file.path(out,'21G_notes.txt'))
  print(overview[seed==SEEDS[1L]]);print(stab);cat('Finished:',out,'\n')
  if(any(log$status!='ok')) warning('Some fits failed; see 21G_fit_status.csv. Do not interpret failures as no cluster.')
})
