# Run from NO_BMI_MR_workflow after Step 16. Figure 4c only.
# No model refitting, no change to MR instruments or existing outputs.
local({
  suppressPackageStartupMessages({library(data.table); library(ggplot2)})
  REPORT_DIR <- NULL # Set explicitly if multiple completed Step 16 runs exist.
  EXPORT_OTHER_DISCOVERY_PANELS <- FALSE # TRUE also regenerates post T and all SHBG plots.
  POSTERIOR_CUTOFF <- 0.80
  # Optional shared view limits for the main pair, e.g. c(0, .52), c(-.08,.24).
  # NULL derives limits from all plotted points and +/-1 SE bars.
  X_LIMITS <- NULL
  Y_LIMITS <- NULL
  IN_PANEL_CLUSTER_LEGEND <- TRUE
  root <- normalizePath(getwd(), mustWork=TRUE)
  if(is.null(REPORT_DIR)) {
    dd <- list.dirs(file.path(root,'results','final_MR_consolidated'),recursive=FALSE,full.names=TRUE)
    dd <- dd[file.exists(file.path(dd,'16_COMPLETE.txt'))]
    if(length(dd)!=1L) stop('Set REPORT_DIR to one completed Step16 run; found ',length(dd))
    REPORT_DIR <- dd
  }
  stopifnot(file.exists(file.path(REPORT_DIR,'16_COMPLETE.txt')))
  input <- file.path(REPORT_DIR,'16_Figure4c_MRClust_assignments.csv')
  d <- fread(input,na.strings=c('NA',''),showProgress=FALSE)
  req <- c('outcome','stratum','hormone','SNP','exposure_beta','exposure_se','outcome_beta_aligned','outcome_se','probability','is_substantive','figure_cluster_label','cluster_class','cluster_mean','excluded_from_final_full_SVMR')
  stopifnot(all(req %in% names(d)),nrow(d)==806L,
            !anyDuplicated(d[,.(outcome,stratum,hormone,SNP)]),
            all(is.finite(d$probability)&d$probability>=0&d$probability<=1),
            all(is.finite(d$exposure_beta)&d$exposure_beta!=0),
            all(is.finite(d$outcome_beta_aligned)),
            all(is.finite(d$exposure_se)&d$exposure_se>=0),
            all(is.finite(d$outcome_se)&d$outcome_se>=0),
            !anyNA(d$is_substantive),!anyNA(d$excluded_from_final_full_SVMR))
  out <- file.path(REPORT_DIR,paste0('figure4c_posterior_',format(Sys.time(),'%Y%m%d_%H%M%S')))
  if(dir.exists(out)) stop('Refusing overwrite: ',out)
  dir.create(out,recursive=TRUE)
  strata <- c(post='Postmenopausal',peri='Perimenopausal',pre='Premenopausal')
  outcomes <- c(mixed='Overall EC',type1='Type I / endometrioid EC')
  # Canonical cluster labels from Step 14, not arbitrary EM component numbers.
  d[, plot_class:=ifelse(is_substantive,figure_cluster_label,'Junk/Null')]
  stopifnot(all(d$plot_class %in% c('T1','T2','S1','Junk/Null')))
  d[, `:=`(x=abs(exposure_beta),y=sign(exposure_beta)*outcome_beta_aligned,
            posterior_group=ifelse(probability>=POSTERIOR_CUTOFF,'Posterior >=80%','Otherwise'))]
  d[, `:=`(x_low=pmax(0,x-exposure_se),x_high=x+exposure_se,
            y_low=y-outcome_se,y_high=y+outcome_se)]
  d[, `:=`(facet_label=factor(unname(strata[stratum]),levels=unname(strata)),
            point_status=posterior_group,
            colour_key=ifelse(plot_class=='Junk/Null','Junk/Null',paste(stratum,plot_class,sep='__')))]
  # An excluded variant keeps its posterior encoding; overlay a cross in optional post-SHBG plots.
  pal <- c('peri__T1'='#EC8B69','peri__T2'='#C92F53','pre__T1'='#EC8B69','pre__T2'='#269B79',
           'post__T1'='#EC8B69','post__T2'='#269B79','post__S1'='#9272AD','peri__S1'='#9272AD','pre__S1'='#9272AD','Junk/Null'='#A6A6A6')
  stopifnot(all(d$colour_key %in% names(pal)))
  shape_vals <- c('Posterior >=80%'=16,'Otherwise'=1)
  shape_labs <- c('Posterior >=80%'=expression(Posterior>=80*'%'),'Otherwise'='Otherwise')
  audit <- list(); slope_audit <- list()
  save_panel <- function(p,stem,w,h) {
    ggsave(file.path(out,paste0(stem,'.pdf')),plot=p,width=w,height=h,units='in',device=grDevices::pdf,useDingbats=FALSE,bg='white')
    if(requireNamespace('svglite',quietly=TRUE)) ggsave(file.path(out,paste0(stem,'.svg')),plot=p,width=w,height=h,units='in',device=svglite::svglite,bg='white')
    message('Saved: ',stem)
  }
  plot_limits <- function(q,main=FALSE) {
    xx <- c(0,max(q$x_high)*1.03)
    yy <- range(c(q$y_low,q$y_high,0)); yy <- yy+c(-1,1)*max(diff(yy)*.045,.002)
    if(main&&!is.null(X_LIMITS)) xx <- X_LIMITS
    if(main&&!is.null(Y_LIMITS)) yy <- Y_LIMITS
    stopifnot(length(xx)==2L,length(yy)==2L,diff(xx)>0,diff(yy)>0)
    if(any(q$x<xx[1]|q$x>xx[2]|q$y<yy[1]|q$y>yy[2])) stop('View limits exclude a point; widen X_LIMITS or Y_LIMITS.')
    if(any(q$x_low<xx[1]|q$x_high>xx[2]|q$y_low<yy[1]|q$y_high>yy[2])) warning('Some SE bars are clipped by the requested view limits; exact bounds retained in audit.')
    list(x=xx,y=yy)
  }
  plot_scatter <- function(q,stem,lims,main=FALSE) {
    q <- copy(q); q[,facet_label:=droplevels(facet_label)]
    # Use the actual fitted MR-Clust component means, including the two-SNP peri T2.
    ln <- unique(q[is_substantive==TRUE,.(outcome,stratum,hormone,facet_label,plot_class,colour_key,cluster_mean)])
    stopifnot(!anyDuplicated(ln[,.(stratum,plot_class)]),all(is.finite(ln$cluster_mean)))
    ln[, `:=`(slope=cluster_mean,slope_source='MR-Clust component mean',panel=stem)]
    qa <- copy(q); qa[,panel:=stem]; audit[[length(audit)+1L]] <<- qa
    slope_audit[[length(slope_audit)+1L]] <<- copy(ln)
    fwrite(ln,file.path(out,paste0(stem,'_line_slopes.csv')))
    # Null/Junk drawn underneath substantive points, open and filled independently.
    q[,draw_order:=as.integer(is_substantive)];setorder(q,draw_order)
    local_key <- main && IN_PANEL_CLUSTER_LEGEND
    colbreaks <- if(local_key) intersect('Junk/Null',unique(q$colour_key)) else unique(q$colour_key)
    collabs <- setNames(sub('^.*__','',colbreaks),colbreaks)
    collabs[collabs=='T1'|collabs=='S1'] <- 'Cluster 1'; collabs[collabs=='T2'] <- 'Cluster 2'
    p <- ggplot(q,aes(x=x,y=y))+
      geom_hline(yintercept=0,colour='grey65',linewidth=.35)+
      geom_segment(aes(x=x_low,xend=x_high,yend=y),colour='grey85',linewidth=.32)+
      geom_segment(aes(x=x,xend=x,y=y_low,yend=y_high),colour='grey85',linewidth=.32)+
      geom_abline(data=ln,aes(slope=slope,colour=colour_key),intercept=0,linewidth=.65,show.legend=FALSE)+
      geom_point(aes(colour=colour_key,shape=point_status),size=2.4,stroke=.8,alpha=.9)+
      scale_colour_manual(values=pal,breaks=colbreaks,labels=collabs,drop=FALSE)+
      scale_shape_manual(values=shape_vals,breaks=names(shape_vals),labels=shape_labs,drop=FALSE)+
      guides(shape=guide_legend(order=1,override.aes=list(colour='black',alpha=1),nrow=1),
             colour=guide_legend(order=2,override.aes=list(shape=16,alpha=1),nrow=1))+
      facet_wrap(~facet_label,nrow=1)+
      scale_x_continuous(expand=expansion(mult=0),breaks=scales::breaks_pretty(n=5))+
      scale_y_continuous(expand=expansion(mult=0),breaks=scales::breaks_pretty(n=5))+
      coord_cartesian(xlim=lims$x,ylim=lims$y,expand=FALSE,clip='on')+
      labs(x=if(unique(q$hormone)=='testo') expression(abs(hat(beta)[Testosterone])) else expression(abs(hat(beta)[SHBG])),y=expression(hat(beta)[EC]))+
      theme_bw(base_size=11)+theme(panel.grid.major=element_line(colour='grey94',linewidth=.25),panel.grid.minor=element_line(colour='grey96',linewidth=.2),
        panel.border=element_rect(colour='grey35',linewidth=.5),strip.background=element_rect(fill='grey90',colour='grey35',linewidth=.5),
        strip.text=element_text(colour='black',size=10),axis.text=element_text(colour='black'),axis.title=element_text(colour='black'),
        panel.spacing=grid::unit(7,'mm'),legend.position='bottom',legend.title=element_blank(),legend.box='horizontal',legend.text=element_text(size=9),
        legend.key.width=grid::unit(4,'mm'),legend.spacing.x=grid::unit(2,'mm'),plot.margin=margin(5,7,3,7),aspect.ratio=1)
    # Panel-specific colour keys, like the Affinity Designer reference. The same
    # 'Cluster 2' label can be red in peri and green in pre without ambiguity.
    if(local_key&&nrow(ln)) {
      dx <- diff(lims$x); dy <- diff(lims$y)
      key <- copy(ln);setorder(key,stratum,plot_class)
      key[, `:=`(i=seq_len(.N),nn=.N),by=facet_label]
      key[, `:=`(kx=lims$x[2]-.36*dx, tx=lims$x[2]-.31*dx,
                ky=lims$y[1]+(.055+.085*(nn-i))*dy,
                key_label=ifelse(plot_class=='T2','Cluster 2','Cluster 1'))]
      rects <- unique(key[,.(facet_label,nn)]);rects[,`:=`(xmin=lims$x[2]-.42*dx,xmax=lims$x[2]-.012*dx,ymin=lims$y[1]+.013*dy,ymax=lims$y[1]+(.105+.085*(nn-1))*dy)]
      p <- p+geom_rect(data=rects,aes(xmin=xmin,xmax=xmax,ymin=ymin,ymax=ymax),inherit.aes=FALSE,fill='white',colour='grey45',linewidth=.35,alpha=.95)+
        geom_point(data=key,aes(x=kx,y=ky,colour=colour_key),inherit.aes=FALSE,shape=15,size=2.6,show.legend=FALSE)+
        geom_text(data=key,aes(x=tx,y=ky,label=key_label),inherit.aes=FALSE,hjust=0,size=3,show.legend=FALSE)
    }
    ex <- q[excluded_from_final_full_SVMR==TRUE]
    if(nrow(ex)) p <- p+geom_point(data=ex,shape=4,colour='black',size=3.1,stroke=.75,show.legend=FALSE)+labs(caption='Discovery before rs630372 exclusion; excluded SNP additionally marked ×.')
    p
  }
  for(oc in names(outcomes)) {
    q <- d[outcome==oc & stratum%in%c('peri','pre') & hormone=='testo']
    stopifnot(uniqueN(q$stratum)==2L)
    lims <- plot_limits(q,main=TRUE)
    stem <- paste0('Fig4c_',oc,'_peri_pre_testo')
    save_panel(plot_scatter(q,stem,lims,main=TRUE),stem,7.1,4.25)
    for(st in c('peri','pre')) {
      stem <- paste0('Fig4c_',oc,'_',st,'_testo')
      save_panel(plot_scatter(q[stratum==st],stem,lims,main=TRUE),stem,4.05,4.25)
    }
    if(EXPORT_OTHER_DISCOVERY_PANELS) for(st in names(strata)) for(hm in c('testo','shbg')) {
      if(hm=='testo'&&st%in%c('peri','pre')) next
      q <- d[outcome==oc&stratum==st&hormone==hm];stopifnot(nrow(q)>0L)
      stem <- paste0('Fig4c_',oc,'_',st,'_',hm)
      save_panel(plot_scatter(q,stem,plot_limits(q)),stem,4.5,4.5)
    }
  }
  fwrite(rbindlist(audit,fill=TRUE),file.path(out,'17C_Figure4c_exact_plotted_data.csv'))
  fwrite(rbindlist(slope_audit,fill=TRUE),file.path(out,'17C_Figure4c_line_slopes.csv'))
  fwrite(d[,.(n_assigned=.N,n_posterior_ge_080=sum(probability>=POSTERIOR_CUTOFF),average_posterior=mean(probability)),by=.(outcome,stratum,hormone,cluster_class,plot_class)],file.path(out,'17C_posterior_summary.csv'))
  writeLines(c('Source: Step16 BMI-unadjusted discovery assignments (no refitting).',
    'Filled circles: individual membership posterior >=0.80; open circles: below 0.80, for all clusters including Null/Junk.',
    'Null and Junk share grey colour for display only; original labels retained in audit.',
    'Horizontal/vertical bars: +/-1 SE. Exposure effects oriented positive, outcome effects reoriented to the same allele.',
    'Lines: actual fitted substantive MR-Clust component means; not cluster-IVW slopes. No line for Null/Junk.',
    'Main panels share x/y ranges within each outcome; axes default to all points and SE bars.',
    'Cluster membership is outcome-informed; posterior measures assignment confidence, not probability of a causal effect.',
    'Discovery post-SHBG fit predates targeted rs630372 exclusion; optional plots retain and mark the excluded SNP.',
    'PDF vector files; SVG if svglite installed.'),file.path(out,'17C_figure_notes.txt'))
  cat('Figure 4c generation complete: ',out,'\n',sep='')
})
