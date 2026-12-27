# Figure 5a alternative: two-SNP HRT SHBG MR scatter (SVMR only).
# Run from NO_BMI_MR_workflow after successful Step 16.
# Uses final action-2 IVW and the exact retained harmonised SNPs.
# No MR-Clust, no Egger, no changes to existing output.
local({
  suppressPackageStartupMessages({library(data.table); library(ggplot2)})
  ROOT <- normalizePath(getwd(), mustWork=TRUE)
  REPORT_DIR <- NULL # Set to completed Step16 directory if more than one exists.
  HARMONISED_FILE <- file.path(ROOT,'prepared','full','SVMR_harmonised_all_actions.csv')
  GENE_MAP_FILE <- NULL # Optional CSV with SNP,gene columns (verified annotations).
  ERROR_BAR_SE <- 1 # Match Figure 4c (1 SE); set 1.96 for approximate 95% CIs.
  COMMON_AXES <- TRUE # Identical scales for overall EC and Type I EC.
  SHOW_WALD_LINES <- TRUE
  SHOW_GENES <- TRUE
  PANEL_WIDTH <- 5.2; PANEL_HEIGHT <- 4.8 # inches
  # Labels transcribed from earlier manuscript panel, not new annotation calls.
  genes <- c(rs858516='SHBG',rs10778215='RP11-328J6.1',rs45446698='CYP3A7')
  stopifnot(is.finite(ERROR_BAR_SE),ERROR_BAR_SE>0)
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
  req <- function(d,cols) {
    if(!all(cols %in% names(d))) stop('Missing columns: ',paste(setdiff(cols,names(d)),collapse=', '))
  }
  full <- rd(file.path(REPORT_DIR,'16_full_primary_action2.csv'))
  sv <- rd(HARMONISED_FILE)
  req(full,c('outcome','group_id','exposure','action','method','n_instruments','beta','se','pval','OR','OR_low','OR_high'))
  req(sv,c('outcome','group_id','action','SNP','keep','exposure_beta','exposure_se','outcome_beta_aligned','outcome_se','reference_effect_allele','reference_other_allele'))
  if(!is.null(GENE_MAP_FILE)) {
    gm <- rd(GENE_MAP_FILE); req(gm,c('SNP','gene'))
    stopifnot(!anyNA(gm$SNP),!anyDuplicated(gm$SNP))
    genes[gm$SNP] <- gm$gene
  }
  sv[,keep:=!is.na(keep)&toupper(as.character(keep))=='TRUE']
  if(anyDuplicated(sv[,.(outcome,group_id,action,SNP)])) stop('Duplicate harmonised SNP keys')
  near <- function(a,b,tol=1e-7) length(a)==length(b)&&all(is.finite(a)&is.finite(b))&&all(abs(a-b)<=tol*pmax(1,abs(a),abs(b)))
  outcomes <- c(mixed='Overall EC',type1='Type I EC')
  dat <- list(); refs <- list(); lines <- list()
  for(oc in names(outcomes)) {
    ref <- full[outcome==oc & group_id=='svmr_hrt_shbg' & exposure=='shbg' & action==2L & method=='Inverse variance weighted']
    stopifnot(nrow(ref)==1L,ref$n_instruments==2L)
    v <- copy(sv[outcome==oc & group_id=='svmr_hrt_shbg' & action==2L & keep==TRUE])
    stopifnot(nrow(v)==2L,!anyDuplicated(v$SNP),!anyNA(v$SNP),
              all(is.finite(v$exposure_beta)&v$exposure_beta!=0),
              all(is.finite(v$exposure_se)&v$exposure_se>=0),
              all(is.finite(v$outcome_beta_aligned)),all(is.finite(v$outcome_se)&v$outcome_se>0))
    # Orient BOTH associations to SHBG-increasing alleles (SEs unchanged).
    v[,orientation:=sign(exposure_beta)]
    v[,`:=`(x=abs(exposure_beta),y=orientation*outcome_beta_aligned,
            effect_allele_oriented=ifelse(orientation>0,reference_effect_allele,reference_other_allele),
            other_allele_oriented=ifelse(orientation>0,reference_other_allele,reference_effect_allele))]
    v[,`:=`(x_low=x-ERROR_BAR_SE*exposure_se,x_high=x+ERROR_BAR_SE*exposure_se,
            y_low=y-ERROR_BAR_SE*outcome_se,y_high=y+ERROR_BAR_SE*outcome_se,
            wald_beta=y/x,wald_se=outcome_se/x,weight=1/outcome_se^2)]
    # Independently reconstruct multiplicative random-effects IVW, no underdispersion.
    den <- sum(v$weight*v$x^2)
    b <- sum(v$weight*v$x*v$y)/den
    Q <- sum(v$weight*(v$y-b*v$x)^2)
    se <- sqrt(max(1,Q/(nrow(v)-1L))/den)
    if(!near(c(b,se),c(ref$beta,ref$se))) stop('Final IVW baseline mismatch: ',oc)
    stopifnot(near(exp(ref$beta),ref$OR))
    v[,`:=`(wald_OR=exp(wald_beta),wald_OR_low=exp(wald_beta-1.96*wald_se),wald_OR_high=exp(wald_beta+1.96*wald_se),
            wald_pval=2*pnorm(-abs(wald_beta/wald_se)),ivw_weight_fraction=weight*x^2/den,gene=unname(genes[SNP]))]
    v[,label:=SNP]
    if(SHOW_GENES) v[!is.na(gene)&nzchar(gene),label:=paste0(SNP,'\n',gene)]
    # The dashed Wald segment joins the origin to its own SNP. The solid IVW
    # segment ends at the largest observed exposure association (no extrapolation).
    ln <- rbindlist(list(data.table(outcome=oc,series='IVW',slope=ref$beta,xend=max(v$x),yend=ref$beta*max(v$x)),
                         v[,.(outcome,series=SNP,slope=wald_beta,xend=x,yend=y)]))
    dat[[oc]] <- v; lines[[oc]] <- ln
    refs[[oc]] <- data.table(outcome=oc,n_instruments=2L,beta=ref$beta,se=ref$se,pval=ref$pval,OR=ref$OR,OR_low=ref$OR_low,OR_high=ref$OR_high,Q=Q,Q_df=1L,Q_pval=pchisq(Q,df=1,lower.tail=FALSE),reconstructed_beta=b,reconstructed_se=se)
  }
  d <- rbindlist(dat); l <- rbindlist(lines); r <- rbindlist(refs)
  # Stable SNP colours across the two EC outcomes; handles different retained IDs.
  snps <- sort(unique(d$SNP))
  palette <- setNames(c('#EC8B69','#269B79','#C92F53','#9272AD')[seq_along(snps)],snps)
  palette <- c(IVW='#224e58',palette)
  ranges <- function(v,ln) {
    list(x=range(c(0,v$x_low,v$x_high,ln$xend)),y=range(c(0,v$y_low,v$y_high,ln$yend)))
  }
  # Leave breathing room for the labels; never trim error bars at zero.
  pad <- function(z,frac=.12) { delta<-diff(z); if(delta==0) delta<-max(abs(z),.01); z+c(-1,1)*frac*delta }
  common <- ranges(d,l)
  out <- file.path(REPORT_DIR,paste0('figure5a_HRT_SHBG_scatter_',format(Sys.time(),'%Y%m%d_%H%M%S')))
  if(dir.exists(out)) stop('Refusing overwrite: ',out)
  dir.create(out,recursive=TRUE)
  save_panel <- function(p,stem,w=PANEL_WIDTH,h=PANEL_HEIGHT) {
    ggsave(file.path(out,paste0(stem,'.pdf')),plot=p,width=w,height=h,units='in',device=grDevices::pdf,useDingbats=FALSE,bg='white',limitsize=FALSE)
    if(requireNamespace('svglite',quietly=TRUE)) ggsave(file.path(out,paste0(stem,'.svg')),plot=p,width=w,height=h,units='in',device=svglite::svglite,bg='white',limitsize=FALSE)
  }
  plots <- list()
  for(oc in names(outcomes)) {
    v <- copy(dat[[oc]]); ln <- copy(lines[[oc]])
    lim <- if(COMMON_AXES) common else ranges(v,ln)
    v[,panel:=paste0('HRT | SHBG MR | ',outcomes[[oc]])]
    ln[,panel:=v$panel[1L]]
    p <- ggplot(v,aes(x=x,y=y)) +
      geom_hline(yintercept=0,colour='grey70',linewidth=.45) +
      geom_vline(xintercept=0,colour='grey70',linewidth=.45) +
      geom_segment(aes(x=x_low,xend=x_high,yend=y),colour='grey75',linewidth=.55) +
      geom_segment(aes(x=x,xend=x,y=y_low,yend=y_high),colour='grey75',linewidth=.55) +
      geom_segment(data=ln[series=='IVW'],aes(x=0,y=0,xend=xend,yend=yend,colour=series),inherit.aes=FALSE,linewidth=.9)
    if(SHOW_WALD_LINES) p <- p+geom_segment(data=ln[series!='IVW'],aes(x=0,y=0,xend=xend,yend=yend,colour=series),inherit.aes=FALSE,linetype='dashed',linewidth=.75,show.legend=FALSE)
    p <- p+geom_point(aes(colour=SNP),shape=16,size=3.4,show.legend=FALSE)
    # Optional repel, otherwise labels are offset in opposite vertical directions.
    if(requireNamespace('ggrepel',quietly=TRUE)) {
      p <- p+ggrepel::geom_text_repel(aes(label=label,colour=SNP),seed=42,size=3.2,box.padding=.5,point.padding=.4,min.segment.length=0,max.overlaps=Inf,show.legend=FALSE)
    } else {
      setorder(v,y,SNP); v[,label_y:=y+c(-1,1)*.07*diff(pad(lim$y))]
      p <- p+geom_text(data=v,aes(x=x,y=label_y,label=label,colour=SNP),inherit.aes=FALSE,size=3.2,show.legend=FALSE)
    }
    p <- p+scale_colour_manual(values=palette,breaks='IVW',labels='IVW') +
      coord_cartesian(xlim=pad(lim$x,.12),ylim=pad(lim$y,.18),expand=FALSE) +
      facet_wrap(~panel) +
      labs(x=expression(abs(hat(beta)[SHBG])),y=expression(hat(beta)[EC]~'(oriented)'),colour=NULL) +
      theme_bw(base_size=12)+theme(panel.grid=element_blank(),panel.border=element_rect(colour='black',linewidth=.65),strip.background=element_rect(fill='grey85',colour='black',linewidth=.65),strip.text=element_text(size=11),axis.text=element_text(colour='black'),legend.position='bottom',legend.key.width=grid::unit(1.4,'lines'),aspect.ratio=1,plot.margin=margin(7,10,7,10))
    plots[[oc]] <- p
    save_panel(p,paste0('Fig5a_',oc,'_HRT_SHBG_scatter'))
  }
  if(requireNamespace('patchwork',quietly=TRUE)) {
    p <- patchwork::wrap_plots(plots,ncol=2,guides='collect') & theme(legend.position='bottom')
    save_panel(p,'Fig5a_HRT_SHBG_scatter_both_outcomes',2*PANEL_WIDTH,PANEL_HEIGHT)
  }
  fwrite(d,file.path(out,'17E_SHBG_scatter_exact_SNP_data.csv'),na='NA')
  fwrite(l,file.path(out,'17E_SHBG_scatter_line_slopes.csv'),na='NA')
  fwrite(r,file.path(out,'17E_SHBG_full_IVW_validation.csv'),na='NA')
  writeLines(c('BMI-unadjusted HRT SHBG SVMR; final action-2 retained SNPs, two per outcome.',
               'Both associations oriented to SHBG-increasing allele; error bars are marginal association uncertainty, not MR confidence bands.',
               paste('Error bars: +/-',ERROR_BAR_SE,'SE.'),
               paste('Show individual Wald slopes:',SHOW_WALD_LINES),
               'Solid IVW line; dashed SNP-specific Wald segments from origin to their own point; no Egger or clustering.',
               'Gene names are previous manuscript labels unless supplied via verified gene map.',
               'No independent causal confirmation from two instruments.'),file.path(out,'17E_notes.txt'))
  print(r)
  message('SHBG scatterplots complete: ',out)
})
