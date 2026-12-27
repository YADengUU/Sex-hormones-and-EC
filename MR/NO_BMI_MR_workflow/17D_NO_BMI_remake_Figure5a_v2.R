# Figure 5a revision: solid point estimates and descending OR ordering.
# HRT SVMR testosterone LOO + SHBG two-SNP deletion.
# Also regenerate separate supplementary HRT three-exposure MVMR LOO panels.
# Run from NO_BMI_MR_workflow after successful Step 16.
local({
  suppressPackageStartupMessages({library(data.table); library(ggplot2)})
  ROOT <- normalizePath(getwd(), mustWork=TRUE)
  REPORT_DIR <- NULL # Set to completed Step16 directory if multiple exist.
  HARMONISED_FILE <- file.path(ROOT,'prepared','full','SVMR_harmonised_all_actions.csv')
  ORDER_BY <- 'OR_desc' # Largest to smallest OR, after All; optional 'pval_desc'
  INCLUDE_MVMR <- TRUE # Separate supplementary panels, not part of Figure 5a.
  GENE_MAP_FILE <- NULL # Optional verified CSV with SNP,gene columns; overrides labels below.
  # Previous manuscript labels transcribed from the supplied Figure 5a.
  # No annotation is inferred for a newly retained SNP. Edit or supply a verified map.
  genes <- c(rs6684361='PPIAP7',rs77766526='CTD-3096M3.1',rs73969326='CYB5A',
             rs61856128='AKR1C2',rs45446698='CYP3A7',rs858516='SHBG',
             rs10778215='RP11-328J6.1')
  stopifnot(ORDER_BY %in% c('pval_desc','OR_desc'))
  if(is.null(REPORT_DIR)) {
    dd <- list.dirs(file.path(ROOT,'results','final_MR_consolidated'),recursive=FALSE,full.names=TRUE)
    dd <- dd[file.exists(file.path(dd,'16_COMPLETE.txt'))]
    if(length(dd)!=1L) stop('Set REPORT_DIR to one completed Step16 run; found ',length(dd))
    REPORT_DIR <- dd
  }
  stopifnot(file.exists(file.path(REPORT_DIR,'16_COMPLETE.txt')))
  rd <- function(path) {
    if(!file.exists(path)) stop('Missing input: ',path)
    fread(path,na.strings=c('NA',''),showProgress=FALSE)
  }
  full <- rd(file.path(REPORT_DIR,'16_full_primary_action2.csv'))
  loo <- rd(file.path(REPORT_DIR,'16_HRT_LOO.csv'))
  sv <- rd(HARMONISED_FILE)
  req <- function(d,cols) { if(!all(cols %in% names(d))) stop('Missing columns: ',paste(setdiff(cols,names(d)),collapse=', ')) }
  req(full,c('outcome','group_id','exposure','action','method','n_instruments','beta','se','pval','OR','OR_low','OR_high'))
  req(loo,c('outcome','group_id','exposure','removed_SNP','n_remaining','beta_full','se_full','beta_LOO','se_LOO','pval_LOO','OR_LOO','OR_low_LOO','OR_high_LOO'))
  req(sv,c('outcome','group_id','action','SNP','keep','exposure_beta','outcome_beta_aligned','outcome_se'))
  sv[,keep:=!is.na(keep)&toupper(as.character(keep))=='TRUE']
  if(anyDuplicated(sv[,.(outcome,group_id,action,SNP)])) stop('Duplicate harmonised SNP keys')
  if(anyDuplicated(loo[,.(outcome,group_id,exposure,removed_SNP)])) stop('Duplicate LOO keys')
  full <- full[action==2L & method %in% c('Inverse variance weighted','MV-IVW_random')]
  if(!is.null(GENE_MAP_FILE)) {
    gm <- rd(GENE_MAP_FILE); req(gm,c('SNP','gene'))
    stopifnot(!anyNA(gm$SNP),!anyDuplicated(gm$SNP))
    genes[gm$SNP] <- gm$gene
  }
  near <- function(a,b,tol=1e-7) length(a)==length(b)&&all(is.finite(a)&is.finite(b))&&all(abs(a-b)<=tol*pmax(1,abs(a),abs(b)))
  get_ref <- function(oc,gid,hm) {
    z <- full[outcome==oc & group_id==gid & exposure==hm]
    if(nrow(z)!=1L) stop('Expected one final IVW row: ',oc,' / ',gid,' / ',hm)
    z
  }
  get_sv <- function(oc,gid,n) {
    v <- sv[outcome==oc & group_id==gid & action==2L & keep==TRUE]
    if(nrow(v)!=n || anyDuplicated(v$SNP)) stop('Unexpected retained instrument set: ',oc,' / ',gid)
    if(!all(is.finite(v$exposure_beta)&v$exposure_beta!=0&is.finite(v$outcome_beta_aligned)&is.finite(v$outcome_se)&v$outcome_se>0)) stop('Invalid harmonised associations')
    v
  }
  # Same multiplicative random-effects IVW convention as Step04 (no underdispersion).
  ivw <- function(v) {
    w <- 1/v$outcome_se^2; x <- v$exposure_beta; y <- v$outcome_beta_aligned
    den <- sum(w*x^2); b <- sum(w*x*y)/den; Q <- sum(w*(y-b*x)^2)
    c(beta=b,se=sqrt(max(1,Q/(nrow(v)-1L))/den))
  }
  shbg_rows <- list()
  for(oc in c('mixed','type1')) {
    ref <- get_ref(oc,'svmr_hrt_shbg','shbg'); stopifnot(ref$n_instruments==2L)
    v <- get_sv(oc,'svmr_hrt_shbg',2L)
    chk <- ivw(v)
    if(!near(unname(chk),c(ref$beta,ref$se))) stop('SHBG two-SNP IVW baseline mismatch: ',oc)
    # Single-SNP Wald ratio, first-order SE, using the OTHER SNP after omission.
    for(i in seq_len(nrow(v))) {
      k <- v[-i]; b <- k$outcome_beta_aligned/k$exposure_beta
      se <- k$outcome_se/abs(k$exposure_beta)
      shbg_rows[[length(shbg_rows)+1L]] <- data.table(outcome=oc,group_id='svmr_hrt_shbg',exposure='shbg',removed_SNP=v$SNP[i],remaining_SNP=k$SNP,n_remaining=1L,beta_full=ref$beta,se_full=ref$se,beta_LOO=b,se_LOO=se,pval_LOO=2*pnorm(-abs(b/se)),OR_LOO=exp(b),OR_low_LOO=exp(b-1.96*se),OR_high_LOO=exp(b+1.96*se))
    }
    # Verify testosterone omissions refer to the actual final action-2 instrument set.
    t <- get_sv(oc,'svmr_hrt_testo',5L)
    tr <- get_ref(oc,'svmr_hrt_testo','testo'); stopifnot(tr$n_instruments==5L)
    tq <- loo[outcome==oc & group_id=='svmr_hrt_testo' & exposure=='testo']
    stopifnot(setequal(t$SNP,tq$removed_SNP),near(unname(ivw(t)),c(tr$beta,tr$se)))
  }
  shbg <- rbindlist(shbg_rows); stopifnot(nrow(shbg)==4L)
  # Use only the validated Step16 LOO results for testosterone and MVMR.
  loo <- rbindlist(list(loo[group_id!='svmr_hrt_shbg'],shbg),fill=TRUE)
  out <- file.path(REPORT_DIR,paste0('figure5a_LOO_OR_',format(Sys.time(),'%Y%m%d_%H%M%S')))
  if(dir.exists(out)) stop('Refusing overwrite: ',out)
  dir.create(out,recursive=TRUE)
  burgundy <- '#8e3240'; teal <- '#224e58'; orange <- '#FF8C32'; green <- '#65BD79'
  outcomes <- c(mixed='Overall EC',type1='Type I / endometrioid EC')
  hormones <- c(testo='Testosterone',shbg='SHBG',e='Oestradiol')
  audit <- list()
  save_panel <- function(p,stem,w,h) {
    ggsave(file.path(out,paste0(stem,'.pdf')),plot=p,width=w,height=h,units='in',device=grDevices::pdf,useDingbats=FALSE,bg='white',limitsize=FALSE)
    if(requireNamespace('svglite',quietly=TRUE)) ggsave(file.path(out,paste0(stem,'.svg')),plot=p,width=w,height=h,units='in',device=svglite::svglite,bg='white',limitsize=FALSE)
  }
  make_panel <- function(oc,gid,hm) {
    ref <- get_ref(oc,gid,hm)
    q <- copy(loo[outcome==oc & group_id==gid & exposure==hm])
    n <- ref$n_instruments
    stopifnot(nrow(q)==n,!anyDuplicated(q$removed_SNP),all(q$n_remaining==n-1L),near(q$beta_full,rep(ref$beta,n)),near(q$se_full,rep(ref$se,n)),near(q$pval_LOO,2*pnorm(-abs(q$beta_LOO/q$se_LOO))),near(q$OR_LOO,exp(q$beta_LOO)),near(q$OR_low_LOO,exp(q$beta_LOO-1.96*q$se_LOO)),near(q$OR_high_LOO,exp(q$beta_LOO+1.96*q$se_LOO)))
    if(ORDER_BY=='pval_desc') setorder(q,-pval_LOO,removed_SNP) else setorder(q,-OR_LOO,removed_SNP)
    d <- rbindlist(list(data.table(SNP='All',remaining_SNP=NA_character_,n_remaining=n,beta=ref$beta,se=ref$se,pval=ref$pval,OR=ref$OR,OR_low=ref$OR_low,OR_high=ref$OR_high,is_all=TRUE,estimator=ref$method),q[,.(SNP=removed_SNP,remaining_SNP,n_remaining,beta=beta_LOO,se=se_LOO,pval=pval_LOO,OR=OR_LOO,OR_low=OR_low_LOO,OR_high=OR_high_LOO,is_all=FALSE,estimator=if(gid=='svmr_hrt_shbg') 'Wald ratio' else ref$method)]),fill=TRUE)
    stopifnot(all(is.finite(d$OR)&is.finite(d$OR_low)&is.finite(d$OR_high)&d$OR_low>0&d$OR_low<=d$OR&d$OR<=d$OR_high),all(is.finite(d$pval)&d$pval>=0&d$pval<=1))
    d[,gene:=unname(genes[SNP])]; d[is_all==TRUE,gene:=NA_character_]
    d[,`:=`(outcome=oc,group_id=gid,exposure=hm,display_order=seq_len(.N),sort_rule=ORDER_BY,y=rev(seq_len(.N)))]
    audit[[length(audit)+1L]] <<- copy(d)
    # Keep SNP and gene labels editable; unknown gene labels remain blank.
    axis_labels <- lapply(seq_len(nrow(d)),function(i) {
      sn <- d$SNP[i]; gn <- d$gene[i]
      if(is.na(gn)||!nzchar(gn)) sn else bquote(.(sn)~~italic(.(gn)))
    })
    axis_labels <- as.expression(axis_labels)
    title <- paste0('HRT | ',hormones[[hm]],if(gid=='mvmr3_hrt') ' MVMR LOO' else if(hm=='shbg') ' deletion MR' else ' LOO MR')
    d[,panel:=title]
    p <- ggplot(d,aes(x=OR,y=y)) +
      geom_vline(xintercept=1,linetype='dashed',colour='grey70',linewidth=.45) +
      geom_hline(yintercept=n+.5,colour='#D73557',linetype='dotted',linewidth=.55) +
      geom_segment(aes(x=OR_low,xend=OR_high,yend=y,colour=is_all),linewidth=.65) +
      geom_segment(aes(x=OR_low,xend=OR_low,y=y-.09,yend=y+.09,colour=is_all),linewidth=.65) +
      geom_segment(aes(x=OR_high,xend=OR_high,y=y-.09,yend=y+.09,colour=is_all),linewidth=.65) +
      # Solid points: fixed colours independent of CI colour mapping.
      geom_point(data=d[is_all==TRUE],aes(x=OR,y=y),inherit.aes=FALSE,
                 shape=16,colour=burgundy,size=3.2) +
      geom_point(data=d[is_all==FALSE],aes(x=OR,y=y),inherit.aes=FALSE,
                 shape=16,colour=orange,size=3.2) +
      scale_colour_manual(values=c('TRUE'=teal,'FALSE'=green)) +
      scale_y_continuous(breaks=d$y,labels=axis_labels,limits=c(.4,n+1.6),expand=expansion(mult=0)) +
      scale_x_continuous(expand=expansion(mult=.05),limits=c(min(1,d$OR_low)*.99,max(1,d$OR_high)*1.01)) +
      facet_wrap(~panel) + labs(x='OR (95% CI)',y='Excluded IV') +
      theme_bw(base_size=12) + theme(panel.grid=element_blank(),panel.border=element_rect(colour='black',linewidth=.65),strip.background=element_rect(fill='grey85',colour='black',linewidth=.65),strip.text=element_text(size=12),axis.text=element_text(colour='black'),axis.title.y=element_text(face='bold'),legend.position='none',plot.margin=margin(6,10,6,10))
    stem <- paste0(if(gid=='mvmr3_hrt') 'Supp_Fig5_LOO_' else 'Fig5a_',oc,'_',gid,'_',hm)
    save_panel(p,stem,7.2,1.35+.42*nrow(d))
    p
  }
  for(oc in names(outcomes)) {
    pt <- make_panel(oc,'svmr_hrt_testo','testo')
    ps <- make_panel(oc,'svmr_hrt_shbg','shbg')
    if(requireNamespace('patchwork',quietly=TRUE)) {
      pc <- patchwork::wrap_plots(pt+labs(x=NULL),ps,ncol=1,heights=c(6,3))
      save_panel(pc,paste0('Fig5a_',oc,'_HRT_T_SHBG'),7.2,5.8)
    }
    if(INCLUDE_MVMR) for(hm in c('testo','shbg','e')) make_panel(oc,'mvmr3_hrt',hm)
  }
  fwrite(shbg,file.path(out,'17D_HRT_SHBG_two_SNP_deletion_estimates.csv'),na='NA')
  fwrite(rbindlist(audit,fill=TRUE),file.path(out,'17D_Figure5a_exact_plotted_data.csv'),na='NA')
  writeLines(c(paste('Order (top to bottom after All):',ORDER_BY),'SHBG omission estimates are single-SNP Wald ratios with first-order SE; not leave-one-out IVW. Full estimates are final Step16 IVW.','Gene labels from previous supplied figure; unmapped SNPs are intentionally blank.','MVMR LOO is separate supplementary output.'),file.path(out,'17D_notes.txt'))
  message('Figure 5a complete: ',out)
})
