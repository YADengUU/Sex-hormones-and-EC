#!/usr/bin/env Rscript
# Exposure-GWAS heterogeneity only. No EC data or MR instruments/results used.
# Run from NO_BMI_MR_workflow. See README for original testing-family checks.
local({
  suppressPackageStartupMessages(library(data.table))
  ROOT <- normalizePath(getwd(), mustWork=TRUE)
  ORIGINAL_ROOT <- file.path(ROOT, '..')
  BMI_DIR <- file.path(ORIGINAL_ROOT, 'tobit_results_jan31')
  NO_BMI_DIR <- file.path(ROOT, 'regression_results')
  CLUMP_DIR <- file.path(ORIGINAL_ROOT, 'clumped_snps')
  INFO_DIR <- file.path(ORIGINAL_ROOT, 'candidates_info')
  # Optional exact original hormone-specific testing list: CSV hormone,SNP (e/testo/shbg).
  LEAD_MANIFEST <- NULL
  # Optional original gene annotation: CSV hormone,SNP,locus.
  LOCUS_FILE <- NULL
  # If only new data are currently available, set FALSE. No comparison is fabricated.
  INCLUDE_BMI <- TRUE
  # Default strict: stop if any planned contrast cannot be evaluated.
  ALLOW_INCOMPLETE <- FALSE
  ALPHA <- 0.05
  hormones <- c('e','testo','shbg'); strata <- c('hrt','pre','peri','post')
  specs <- if(INCLUDE_BMI) c('BMI','NO_BMI') else 'NO_BMI'
  st_file <- c(hrt='hrt',pre='premp',peri='perimp',post='postmp')
  h_file <- c(e='estradiol',testo='testo',shbg='shbg')
  h_info <- c(e='e2',testo='testo',shbg='shbg')
  out <- file.path(ROOT,'results','cross_stratum_Ztests',format(Sys.time(),'%Y%m%d_%H%M%S'))
  if(dir.exists(out)) stop('Output exists: ',out)
  dir.create(out,recursive=TRUE)
  write <- function(d,nm) fwrite(d,file.path(out,nm),na='NA')
  used <- character()
  read <- function(f) {
    if(!file.exists(f)) stop('Missing input: ',f)
    used <<- unique(c(used,normalizePath(f)))
    fread(f,data.table=FALSE,na.strings=c('NA','NaN',''))
  }
  need <- function(d,nm,f) if(!all(nm %in% names(d))) stop(f,': missing ',paste(setdiff(nm,names(d)),collapse=', '))
  norm <- function(x) {
    x <- trimws(as.character(x)); x <- sub('^X([0-9]+)\\.([0-9]+)_','\\1:\\2_',x,ignore.case=TRUE)
    x <- sub('^(rs[0-9]+)_[0-9]+$','\\1',x,ignore.case=TRUE)
    toupper(x)
  }
  key <- function(d,cols) { if(!nrow(d)) return(character()); do.call(paste,c(unname(as.list(d[,cols,drop=FALSE])),sep='\034')) }
  # Original MR_EC.R lead lists BEFORE EC matching; do not use harmonised MR SNP lists.
  if(!is.null(LEAD_MANIFEST)) {
    leads <- read(LEAD_MANIFEST);need(leads,c('hormone','SNP'),LEAD_MANIFEST)
    leads <- leads[,c('hormone','SNP')]; leads$SNP <- norm(leads$SNP)
  } else {
    e <- c('rs12432278','rs118109109','rs758982947','rs58400555','rs75770066','rs1647104','rs16991615','rs11031005','rs1799941','rs45446698')
    leads <- rbindlist(c(list(data.frame(hormone='e',SNP=norm(e))),lapply(c('testo','shbg'),function(h) {
      ids <- unlist(lapply(strata,function(st) {
        f <- file.path(CLUMP_DIR,paste0(st_file[[st]],'_',h,'_clumped.txt'));d<-read(f);need(d,'ID',f);norm(d$ID)
      }),use.names=FALSE)
      data.frame(hormone=h,SNP=unique(ids))
    })))
    leads <- as.data.frame(leads)
  }
  leads <- unique(leads);stopifnot(all(leads$hormone %in% hormones),all(hormones %in% leads$hormone),!anyNA(leads$SNP),all(nzchar(leads$SNP)))
  leads$SNP <- as.character(leads$SNP); write(leads,'18_original_testing_universe.csv')
  fam <- as.data.frame(table(leads$hormone),stringsAsFactors=FALSE);names(fam)<-c('hormone','n_leads');fam$n_tests<-3L*fam$n_leads;fam$threshold<-ALPHA/fam$n_tests
  write(fam,'18_testing_families.csv');print(fam,row.names=FALSE)
  # Original candidate metadata (7 columns in MR_EC.R). For BMI SHBG the original
  # regression ID is bare: its counted allele is the original Test(ed)_Allele.
  # Metadata also provides the allele pair for validating cross-specification coding.
  meta <- function(h,st) {
    f <- file.path(INFO_DIR,paste0('candidates_info_',h_info[[h]],'_',st_file[[st]],'.txt'))
    d <- read(f); if(ncol(d)!=7L) stop('Unexpected metadata schema: ',f)
    names(d)<-c('CHR','POS','SNP','EA','OA','EAF','N');d$SNP<-norm(d$SNP)
    d$EA<-toupper(trimws(as.character(d$EA)));d$OA<-toupper(trimws(as.character(d$OA)))
    d<-unique(d[,c('SNP','EA','OA')]);if(anyDuplicated(d$SNP)) stop('Ambiguous original allele metadata: ',f)
    d
  }
  # Metadata may only include selected candidates; assemble reference allele pairs
  # from all available stratum-specific candidate metadata for a hormone.
  md <- list(); pairs <- list()
  for(h in hormones) {
    ml <- lapply(strata,function(st) meta(h,st)); names(ml)<-strata;md[[h]]<-ml
    z<-as.data.frame(rbindlist(ml)); z<-z[z$SNP %in% leads$SNP[leads$hormone==h],]
    if(anyNA(z[,c('EA','OA')])||any(z$EA==z$OA)) stop('Invalid allele pair for ',h)
    z$pair<-paste(pmin(z$EA,z$OA),pmax(z$EA,z$OA),sep='/')
    if(anyDuplicated(unique(z[,c('SNP','pair')])$SNP)) stop('Different allele pairs across original strata: ',h)
    pairs[[h]]<-z[!duplicated(z$SNP),]
  }
  rows <- list()
  for(spec in specs) for(h in hormones) for(st in strata) {
    suffix <- if(spec=='NO_BMI'&&h=='shbg') 'shbg_linear_from_testo_raw.txt' else paste0(h_file[[h]],'_tobit.txt')
    f <- file.path(if(spec=='BMI') BMI_DIR else NO_BMI_DIR,paste0(st,'_',suffix))
    d <- read(f)
    # Original SHBG regression files use beta (or BETA), whereas the
    # Tobit and new linear-regression files use slope. Standardise only
    # the required columns, without changing the original input files.
    for(target in c('snp_id','slope','se')) {
      aliases <- if(target=='slope') c('slope','beta') else target
      hit <- which(tolower(trimws(names(d))) %in% aliases)
      if(length(hit)!=1L) stop(f, ': expected exactly one column for ', target,
        '; found ', length(hit), '. Available columns: ', paste(names(d), collapse=', '))
      names(d)[hit] <- target
    }
    need(d,c('snp_id','slope','se'),f)
    if(spec=='NO_BMI' && nrow(d)!=400L) stop('Expected 400 raw rows in ',f)
    raw <- trimws(as.character(d$snp_id)); ids <- norm(raw)
    # Old SHBG ID lacks counted-allele suffix; match bare variant first.
    candidates <- leads$SNP[leads$hormone==h]
    bare <- (spec=='BMI' && h=='shbg') & (ids %in% candidates)
    stripped <- norm(sub('_[ACGT]+$','',raw,ignore.case=TRUE))
    allele <- toupper(sub('^.*_','',raw)); ids[!bare] <- stripped[!bare]
    allele[!bare & !grepl('_[ACGT]+$',raw,ignore.case=TRUE)] <- NA_character_
    allele[bare] <- md[[h]][[st]]$EA[match(ids[bare],md[[h]][[st]]$SNP)]
    if(anyDuplicated(ids[ids %in% candidates])) stop('Duplicated candidate variant in ',f)
    idx<-match(candidates,ids); a<-allele[idx]; p<-pairs[[h]][match(candidates,pairs[[h]]$SNP),]
    # Use the first verified original metadata orientation, prioritising HRT
    # then pre/peri/post, for every stratum and both specifications.
    # CYP3A7 rs45446698 uses G to match the published narrative.
    ea<-p$EA;oa<-p$OA
    flip_ref<-candidates=='RS45446698' & !is.na(oa) & oa=='G'
    tmp<-ea[flip_ref];ea[flip_ref]<-oa[flip_ref];oa[flip_ref]<-tmp
    valid_pair<-!is.na(ea)&!is.na(oa)&!is.na(a)&(a==ea|a==oa)
    # If per-stratum metadata not present, do not infer a bare SHBG allele.
    sign<-ifelse(valid_pair,ifelse(a==ea,1,-1),NA_real_)
    b<-as.numeric(d$slope[idx]); s<-as.numeric(d$se[idx]); status<-if('status'%in%names(d)) as.character(d$status[idx]) else rep('ok',length(idx))
    ok<-!is.na(idx)&valid_pair&is.finite(b)&is.finite(s)&s>0&!is.na(status)&status=='ok'
    why<-ifelse(is.na(idx),'missing regression',ifelse(!valid_pair,'unverified counted allele/pair',ifelse(!ok,'invalid regression','ok')))
    rows[[length(rows)+1L]]<-data.frame(specification=spec,hormone=h,stratum=st,SNP=candidates,raw_id=raw[idx],counted_allele=a,effect_allele=ea,other_allele=oa,raw_beta=b,beta=ifelse(ok,b*sign,NA_real_),se=ifelse(ok,s,NA_real_),n_used=if('n_used'%in%names(d)) d$n_used[idx] else NA_real_,status=why,source=f)
  }
  a<-as.data.frame(rbindlist(rows));stopifnot(!anyDuplicated(key(a,c('specification','hormone','SNP','stratum'))))
  a$lower<-a$beta-1.96*a$se;a$upper<-a$beta+1.96*a$se
  write(a,'18_aligned_GWAS_effects.csv');write(a[a$status!='ok',],'18_missing_or_invalid_associations.csv')
  write(data.frame(path=used,md5=unname(tools::md5sum(used))),'18_input_manifest.csv')
  if(!ALLOW_INCOMPLETE && any(a$status!='ok')) stop('Incomplete candidate associations. Review 18_missing_or_invalid_associations.csv in ',out,'; no tests run. Resolve missing inputs/allele metadata; do not shrink the testing family.')
  # Standard independent-strata z-test; never compare BMI vs NO_BMI as independent.
  tests<-list()
  for(spec in specs) for(h in hormones) for(st in setdiff(strata,'hrt')) {
    x<-a[a$specification==spec&a$hormone==h&a$stratum=='hrt',];y<-a[a$specification==spec&a$hormone==h&a$stratum==st,];y<-y[match(x$SNP,y$SNP),]
    stopifnot(identical(x$SNP,y$SNP),identical(x$effect_allele,y$effect_allele))
    delta<-x$beta-y$beta; sd<-sqrt(x$se^2+y$se^2);z<-delta/sd;p<-2*pnorm(-abs(z));m<-fam$n_tests[match(h,fam$hormone)]
    tests[[length(tests)+1L]]<-data.frame(specification=spec,hormone=h,SNP=x$SNP,effect_allele=x$effect_allele,contrast=st,beta_HRT=x$beta,se_HRT=x$se,beta_nonHRT=y$beta,se_nonHRT=y$se,delta=delta,se_delta=sd,delta_lower=delta-1.96*sd,delta_upper=delta+1.96*sd,Z=z,p=p,n_tests=m,p_bonf=pmin(1,p*m),significant=p*m<ALPHA)
  }
  t<-as.data.frame(rbindlist(tests));stopifnot(nrow(t)==length(specs)*sum(fam$n_tests))
  write(t,'18_all_pairwise_Ztests.csv');write(t[t$specification=='NO_BMI',],'18_all_pairwise_Ztests_NO_BMI.csv');write(t[which(t$significant),],'18_significant_HRT_contrasts.csv')
  sig<-unique(t[which(t$significant),c('specification','hormone','SNP')]);write(sig,'18_significant_SNP_hormone_pairs.csv')
  if(INCLUDE_BMI) {
    ps<-leads; kk<-key(ps,c('hormone','SNP'))
    ps$significant_BMI<-kk %in% key(sig[sig$specification=='BMI',],c('hormone','SNP'))
    ps$significant_NO_BMI<-kk %in% key(sig[sig$specification=='NO_BMI',],c('hormone','SNP'))
    for(sp in specs) {
      bad<-t[t$specification==sp & is.na(t$significant),]
      col<-paste0('significant_',sp)
      ps[[col]][!ps[[col]] & kk %in% key(bad,c('hormone','SNP'))]<-NA
    }
    ps$classification<-with(ps,ifelse(is.na(significant_BMI)|is.na(significant_NO_BMI),'not evaluable',ifelse(significant_BMI&significant_NO_BMI,'retained',ifelse(significant_BMI,'BMI only',ifelse(significant_NO_BMI,'NO_BMI only','neither')))))
    write(ps,'18_SNP_hormone_selection_comparison.csv')
    print(with(ps,table(hormone,classification)))
  }
  if(INCLUDE_BMI) {
    b<-t[t$specification=='BMI',];n<-t[t$specification=='NO_BMI',];k<-c('hormone','SNP','contrast','effect_allele');b$specification<-NULL;n$specification<-NULL
    comp<-merge(b,n,by=k,suffixes=c('_BMI','_NO_BMI'),all=TRUE);stopifnot(nrow(comp)==sum(fam$n_tests))
    comp$classification<-with(comp,ifelse(is.na(significant_BMI)|is.na(significant_NO_BMI),'not evaluable',ifelse(significant_BMI&significant_NO_BMI,'retained',ifelse(significant_BMI,'BMI only',ifelse(significant_NO_BMI,'NO_BMI only','neither')))))
    write(comp,'18_BMI_vs_NO_BMI_Ztests_comparison.csv');print(with(comp,table(hormone,classification)))
    # Descriptive comparison only: no p-value for the change in delta between specifications.
    comp$delta_change_NO_BMI_minus_BMI<-comp$delta_NO_BMI-comp$delta_BMI
    write(comp,'18_BMI_vs_NO_BMI_Ztests_comparison.csv')
  }
  # Select each specification independently for the main panels; use the union for paired supplementary panels.
  a$locus<-NA_character_
  known<-data.frame(SNP=norm(c('rs45446698','rs1647104','rs12432278','rs77766526','rs11065365','rs858516','rs1260326','rs7916868')),locus=c('CYP3A7','RP11-110L15.1','IGHV3-7','CTD-3096M3.1','HNF1A-AS1','SHBG','GCKR','JMJD1C'))
  a$locus<-known$locus[match(a$SNP,known$SNP)]
  if(!is.null(LOCUS_FILE)) {l<-read(LOCUS_FILE);need(l,c('hormone','SNP','locus'),LOCUS_FILE);l$SNP<-norm(l$SNP);stopifnot(!anyDuplicated(key(l,c('hormone','SNP'))));j<-match(key(a,c('hormone','SNP')),key(l,c('hormone','SNP')));a$locus[!is.na(j)]<-l$locus[j[!is.na(j)]]}
  a$significant_vs_HRT<-NA
  j<-match(key(transform(a,contrast=stratum),c('specification','hormone','SNP','contrast')),key(t,c('specification','hormone','SNP','contrast')))
  a$significant_vs_HRT<-t$significant[j]
  a$selected_in_spec<-key(a,c('specification','hormone','SNP')) %in% key(sig,c('specification','hormone','SNP'))
  union<-unique(sig[,c('hormone','SNP')]);a$selected_in_either<-key(a,c('hormone','SNP')) %in% key(union,c('hormone','SNP'))
  write(a[a$selected_in_spec,],'18_Figure5b_plot_data.csv');write(a[a$selected_in_either,],'18_Figure5b_paired_plot_data.csv')
  write(data.frame(path=used,md5=unname(tools::md5sum(used))),'18_input_manifest.csv')
  # Optional vector forest plots. Common x scale per hormone in paired panels.
  if(requireNamespace('ggplot2',quietly=TRUE)) {
    library(ggplot2)
    pal<-c(pre='#E9AE3B',peri='#9AB65B',post='#E58A8B',hrt='#9456BA')
    labs_h<-c(e='Oestradiol',testo='Testosterone',shbg='SHBG')
    for(h in hormones) for(mode in c(specs,if(INCLUDE_BMI) 'paired')) {
      sel <- if(mode=='paired') a$selected_in_either else (a$specification==mode & a$selected_in_spec)
      q<-a[a$hormone==h & sel,]
      if(!nrow(q)) next
      q$label<-paste0(sub('^RS','rs',q$SNP),ifelse(is.na(q$locus),'',paste0('  ',q$locus)))
      lev<-sort(unique(q$label));q$label<-factor(q$label,levels=rev(lev));q$specification<-factor(q$specification,levels=c('BMI','NO_BMI'),labels=c('BMI adjusted','BMI unadjusted'))
      q$y<-as.numeric(q$label)+c(pre=.27,peri=.09,post=-.09,hrt=-.27)[q$stratum]
      q$marker<-ifelse(q$stratum=='hrt','HRT',ifelse(is.na(q$significant_vs_HRT),'Not tested',ifelse(q$significant_vs_HRT,'Significant difference','Other')))
      p<-ggplot(q,aes(x=beta,y=y,colour=stratum))+geom_vline(xintercept=0,linetype='dashed',colour='grey65')+geom_segment(aes(x=lower,xend=upper,yend=y),linewidth=.65)+geom_point(aes(shape=marker),size=2.5)+scale_colour_manual(values=pal,breaks=c('pre','peri','post','hrt'),labels=c('Pre','Peri','Post','HRT'))+scale_shape_manual(values=c(HRT=18,'Significant difference'=18,Other=1,'Not tested'=4))+scale_y_continuous(breaks=seq_along(lev),labels=rev(lev))+facet_grid(.~specification)+labs(title=labs_h[[h]],x='Genetic effect (beta; 95% CI)',y=NULL,colour=NULL,shape=NULL)+theme_bw(base_size=11)+theme(panel.grid.minor=element_blank(),legend.position='bottom')
      stem<-file.path(out,paste0('Fig5b_',h,'_',mode));w<-if(mode=='paired') 10 else 6.3;ht<-max(2.8,1.9+.65*length(lev))
      ggsave(paste0(stem,'.pdf'),p,width=w,height=ht)
      if(requireNamespace('svglite',quietly=TRUE)) ggsave(paste0(stem,'.svg'),p,width=w,height=ht,device=svglite::svglite)
    }
  }
  writeLines(c('Exposure GWAS only; no MR or EC outcome data.', 'Bonferroni: 3 contrasts x original hormone-specific unique lead variants; within each specification.', 'Independent-strata z-tests assume negligible cross-stratum covariance; confirm disjoint samples and relatedness assumptions.', 'BMI vs NO_BMI comparison is descriptive; same participants across models make independent-model difference tests invalid.', 'SHBG NO_BMI estimates use testosterone-genotype matched samples; compare sample membership and phenotype scaling to original SHBG before attributing differences solely to BMI.', 'For each variant, the common effect allele follows first available original metadata (HRT, pre, peri, post; rs45446698 G); beta signs can differ from older plots without changing p-values.', 'Plot intervals are normal 95% CIs, not multiplicity-adjusted intervals.', 'Confirm original testing universe against the original cross-stratum test output before publication.'),file.path(out,'18_analysis_notes.txt'))
  cat('Completed:',out,'\n')
})
