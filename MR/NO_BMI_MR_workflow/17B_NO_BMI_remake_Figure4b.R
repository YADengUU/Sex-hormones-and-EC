# Step 17B: Figure 4b only (cluster SVMR IVW only).
# Derived from original 17_NO_BMI_remake_MR_figures.R.
# Run after successful Step 16 from NO_BMI_MR_workflow.
# Vector PDF/SVG panels; no new MR estimates or changes to source CSVs.
local({
  suppressPackageStartupMessages({library(data.table);library(ggplot2)})
  root<-normalizePath(getwd(),mustWork=TRUE)
  REPORT_DIR<-NULL # Set to exact Step16 output path if several completed runs exist.
  if(is.null(REPORT_DIR)) {
    dd<-list.dirs(file.path(root,'results','final_MR_consolidated'),recursive=FALSE,full.names=TRUE)
    dd<-dd[file.exists(file.path(dd,'16_COMPLETE.txt'))]
    if(length(dd)!=1L) stop('Set REPORT_DIR to one completed Step16 run; found ',length(dd))
    REPORT_DIR<-dd
  }
  stopifnot(file.exists(file.path(REPORT_DIR,'16_COMPLETE.txt')))
  out<-file.path(REPORT_DIR,paste0('figure4b_IVW_cluster_SVMR_',format(Sys.time(),'%Y%m%d_%H%M%S')))
  if(dir.exists(out)) stop('Refusing overwrite: ',out);dir.create(out,recursive=TRUE)
  rd<-function(n) fread(file.path(REPORT_DIR,n),na.strings=c('NA',''),showProgress=FALSE)
  # Keep the complete Step 16 data as an immutable reference.
  b_all<-rd('16_Figure4b_T_SHBG_MR.csv')
  stopifnot(nrow(b_all)==160L,
            all(c('scope','analysis_family','method') %in% names(b_all)),
            !anyNA(b_all$scope),!anyNA(b_all$analysis_family),!anyNA(b_all$method))
  remove<-with(b_all, scope=='rediscovered_cluster' & analysis_family=='SVMR' &
                         method!='Inverse variance weighted')
  stopifnot(any(remove),all(b_all$method[remove] %in% c('Weighted median','MR Egger')))
  b<-b_all[!remove]
  # Check that all full-instrument estimates and all MVMR rows are identical.
  stopifnot(identical(b_all[scope=='full'],b[scope=='full']),
            identical(b_all[analysis_family=='MVMR'],b[analysis_family=='MVMR']),
            all(b[scope=='rediscovered_cluster' & analysis_family=='SVMR',method]=='Inverse variance weighted'),
            identical(b_all[scope=='rediscovered_cluster' & analysis_family=='SVMR' & method=='Inverse variance weighted'],
                      b[scope=='rediscovered_cluster' & analysis_family=='SVMR']))
  message('Figure 4b: ',nrow(b_all),' input rows; ',sum(remove),
          ' non-IVW cluster SVMR rows removed; ',nrow(b),' retained.')
  print(b[, .N, by=.(scope,analysis_family,method)])
  fwrite(b_all[remove],file.path(out,'17B_removed_cluster_SVMR_methods.csv'),na='NA')
  strata<-c(post='Postmenopausal',peri='Perimenopausal',pre='Premenopausal',hrt='HRT users')
  outcomes<-c(mixed='Overall EC',type1='Type I / endometrioid EC')
  hormones<-c(e='Oestradiol',testo='Testosterone',shbg='SHBG')
  burgundy<-'#8e3240';teal<-'#224e58'
  methods<-c('IVW / Wald','Median','Egger')
  method_label<-function(x) fcase(x%in%c('Wald ratio','Inverse variance weighted','MV-IVW_random'),methods[1],x%in%c('Weighted median','MV-Median_bootstrap10000'),methods[2],x%in%c('MR Egger','MV-Egger_oriented_to_testo'),methods[3],default=NA_character_)
  theme_panel<-function() theme_classic(base_size=11)+theme(axis.text=element_text(colour='black'),axis.title.x=element_text(face='bold'),axis.line.y=element_blank(),axis.ticks.y=element_blank(),plot.title=element_text(face='bold',size=11),plot.subtitle=element_text(size=9),plot.caption=element_text(size=8,hjust=0),legend.position='bottom',legend.title=element_blank(),plot.margin=margin(8,12,8,10))
  save_panel<-function(p,stem,w=6.25,h=3.65) {
    ggsave(file.path(out,paste0(stem,'.pdf')),plot=p,width=w,height=h,units='in',device=grDevices::pdf,useDingbats=FALSE,bg='white',limitsize=FALSE)
    if(requireNamespace('svglite',quietly=TRUE)) ggsave(file.path(out,paste0(stem,'.svg')),plot=p,width=w,height=h,units='in',device=svglite::svglite,bg='white',limitsize=FALSE)
    message('Saved: ',stem)
  }
  # Explicit plot clipping. The actual CI remains in the source and plot audit.
  # Clip only intervals, not point estimates; all point estimates must be in range.
  clip_ci<-function(d,lim) {
    stopifnot(all(is.finite(d$OR)),all(is.finite(d$OR_low)&d$OR_low>0),all(is.finite(d$OR_high)),all(d$OR_low<=d$OR&d$OR<=d$OR_high),all(d$OR>=lim[1]&d$OR<=lim[2]))
    d[,`:=`(draw_low=pmax(OR_low,lim[1]),draw_high=pmin(OR_high,lim[2]),clip_left=OR_low<lim[1],clip_right=OR_high>lim[2])];d
  }
  audit<-list();record<-function(d,stem) {z<-copy(d);z[,panel:=stem];audit[[length(audit)+1L]]<<-z}
  # Panel-specific limits: preserve prior peri T display for overall EC; annotate
  # both ends of any truncated intervals. Other ranges include all point estimates.
  # Change these view-only settings without changing the estimates.
  LIMITS<-list(mixed__peri__testo=c(.75,4.5),type1__peri__testo=c(.75,2.5),type1__post__shbg=c(.10,2.0))
  # Linear scales match the prior manuscript; optional log scale below.
  USE_LOG_AXIS<-FALSE
  bounds<-function(d,lim=NULL) {
    if(!is.null(lim)) {if(any(d$OR<lim[1]|d$OR>lim[2])) stop('A point lies outside configured axis; adjust LIMITS');return(lim)}
    z<-range(c(d$OR_low,d$OR_high,1));pad<-diff(z)*.075
    c(max(z[1]-pad,.001),z[2]+pad)
  }
  # Stable shape semantics across panels: full SVMR circle, MVMR diamond;
  # alternate open/filled forms for selected clusters. Legend gives actual n.
  shapes<-c('SVMR: all'=16,'SVMR: T1'=1,'SVMR: T2'=0,'SVMR: S1'=1,'MVMR: all'=18,'MVMR A: T1+S1'=17,'MVMR A: T2+S1'=2,'MVMR B: T1+S1'=15,'MVMR B: T2+S1'=22)
  forest<-function(d,title,stem,lim=NULL,subtitle=NULL) {
    d<-copy(d);d[,method_row:=method_label(method)];stopifnot(!anyNA(d$method_row),!anyDuplicated(d[,.(series,method_row)]))
    order_series<-names(shapes)[names(shapes)%in%unique(d$series)];stopifnot(length(order_series)==uniqueN(d$series))
    s<-unique(d[,.(series,n_instruments)]);stopifnot(!anyDuplicated(s$series))
    lab<-setNames(paste0(s$series,' (n=',s$n_instruments,')'),s$series)
    d[,y:=4-match(method_row,methods)+(match(series,order_series)-(length(order_series)+1)/2)*min(.13,.72/max(1,length(order_series)-1))]
    lim<-bounds(d,lim);d<-clip_ci(d,lim);record(d,stem)
    p<-ggplot(d,aes(x=OR,y=y))+geom_vline(xintercept=1,colour='grey65',linetype='dashed',linewidth=.5)+geom_segment(aes(x=draw_low,xend=draw_high,yend=y),colour=teal,linewidth=.7)+geom_point(aes(shape=series),colour=burgundy,fill=burgundy,size=2.8,stroke=.9)+scale_shape_manual(values=shapes,breaks=order_series,labels=lab[order_series])+scale_y_continuous(breaks=1:3,labels=rev(methods),limits=c(.5,3.5),expand=expansion(mult=0))+labs(title=title,subtitle=subtitle,x='Odds ratio (95% CI)',y=NULL)+theme_panel()+theme(axis.text.y=element_text(face='bold'),legend.text=element_text(size=8))+guides(shape=guide_legend(ncol=2,byrow=TRUE))
    # Arrows and exact numerical bounds when cropped. Text is positioned inside axis.
    L<-d[clip_left==TRUE];R<-d[clip_right==TRUE];dx<-diff(lim)*.035
    if(nrow(L)) p<-p+geom_segment(data=L,aes(x=draw_low+dx,xend=draw_low,yend=y),colour=teal,arrow=grid::arrow(length=grid::unit(1.6,'mm'),type='closed'))+geom_text(data=L,aes(x=draw_low+dx,y=y+.11,label=formatC(OR_low,digits=3,format='fg')),hjust=0,size=2.4,colour=teal)
    if(nrow(R)) p<-p+geom_segment(data=R,aes(x=draw_high-dx,xend=draw_high,yend=y),colour=teal,arrow=grid::arrow(length=grid::unit(1.6,'mm'),type='closed'))+geom_text(data=R,aes(x=draw_high-dx,y=y+.11,label=formatC(OR_high,digits=3,format='fg')),hjust=1,size=2.4,colour=teal)
    if(USE_LOG_AXIS) p<-p+scale_x_log10()
    p+coord_cartesian(xlim=lim,expand=FALSE,clip='on')
  }
  series_for<-function(d) {
    d<-copy(d);d[,series:=ifelse(scope=='full',paste0(analysis_family,': all'),ifelse(analysis_family=='SVMR',paste0('SVMR: ',cluster_label),paste0('MVMR ',selection_family,': ',instrument_set)))];d
  }
  # Figure 4b only: the original six individual cells and optional combined grid.
  for(oc in names(outcomes)) {
    panels<-list()
    for(st in c('post','peri','pre')) for(hm in c('testo','shbg')) {
      q<-series_for(b[outcome==oc & stratum==st & exposure==hm]);stopifnot(nrow(q[series=='SVMR: all'])==3L,nrow(q[series=='MVMR: all'])==3L)
      stem<-paste0('Fig4b_ROW_',oc,'_',st,'_',hm,'_A_only_clusterSVMR_IVW');note<-if(oc=='mixed'&&st=='peri') 'T2 exploratory: SVMR n=2; MVMR conditional testosterone F=6.82' else NULL
      pp<-forest(q,paste0(strata[st],' | ',hormones[hm]),stem,LIMITS[[paste(oc,st,hm,sep='__')]],note);save_panel(pp,stem);panels[[paste(st,hm)]]<-pp
    }
    if(requireNamespace('patchwork',quietly=TRUE)) {pp<-patchwork::wrap_plots(panels,ncol=2);save_panel(pp,paste0('Fig4b_',oc,'_six_panels_clusterSVMR_IVW'),12.5,10.95)}
  }
  # Verify that the 12 individual plots account for exactly the retained rows.
  stopifnot(length(audit)==12L,sum(vapply(audit,nrow,integer(1)))==nrow(b))
  plotted<-rbindlist(audit,fill=TRUE,use.names=TRUE)
  stopifnot(!anyDuplicated(plotted[,.(outcome,stratum,exposure,series,method)]))
  fwrite(plotted,file.path(out,'17B_Figure4b_exact_plotted_data.csv'),na='NA')
  writeLines(c('Figure 4b only; final Step16 estimates; no MR refitting.',
    'Full SVMR and all MVMR methods retained. Selected cluster SVMR: IVW only.',
    'Approach A cluster MVMR; high-confidence/stable-core cluster SVMR; all cluster results exploratory.',
    'Original shapes, per-series offsets, colours, panel sizes, configured axis limits and CI truncation annotations retained.',
    'Automatically calculated axes use retained rows only.',
    'PDFs are vector outputs; SVG optional (svglite); combined six-panel grids optional (patchwork).',
    paste('Input rows:',nrow(b_all),'Removed:',sum(remove),'Plotted:',nrow(b))),file.path(out,'17B_figure_notes.txt'))
  cat('Figure 4b generation complete:',out,'\n')
})
