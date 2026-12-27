# Run after successful Step16, from NO_BMI_MR_workflow.
# Editable PDF/SVG panels; no new MR estimates. Optional patchwork combined figures.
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
  out<-file.path(REPORT_DIR,paste0('figures_',format(Sys.time(),'%Y%m%d_%H%M%S')))
  if(dir.exists(out)) stop('Refusing overwrite: ',out);dir.create(out,recursive=TRUE)
  rd<-function(n) fread(file.path(REPORT_DIR,n),na.strings=c('NA',''),showProgress=FALSE)
  a<-rd('16_Figure4a_E2_SVMR.csv');b<-rd('16_Figure4b_T_SHBG_MR.csv');c4<-rd('16_Figure4c_MRClust_assignments.csv');h<-rd('16_Figure5_HRT_MR.csv');loo<-rd('16_HRT_LOO.csv')
  stopifnot(nrow(a)==6L,nrow(b)==160L,nrow(c4)==806L,nrow(h)==28L,nrow(loo)==46L)
  # Figures follow the current agreed analysis hierarchy: non-HRT E2 in 4a;
  # T/SHBG full+selected cluster MR in 4b; earlier rediscovery fits in 4c;
  # HRT SVMR/3-exposure MVMR and LOO panels exported separately for Fig5.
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
  FIG4C_SLOPE_MODE<-'MRClust_mean' # or 'cluster_IVW' (selected IVW; 2-SNP cluster remains discovery slope)
  stopifnot(FIG4C_SLOPE_MODE%in%c('MRClust_mean','cluster_IVW'))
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
  # 4a and 4b; stand-alone six cells preserve original assembly workflow.
  for(oc in names(outcomes)) {
    q<-copy(a[outcome==oc]);stopifnot(nrow(q)==3L);q[,label:=factor(paste0(strata[stratum],' (n=',n_instruments,')'),levels=rev(paste0(strata[c('post','peri','pre')],' (n=',n_instruments[match(c('post','peri','pre'),stratum)],')')))];stem<-paste0('Fig4a_',oc,'_estradiol_SVMR');record(q,stem)
    p4a<-ggplot(q,aes(x=OR,y=label))+geom_vline(xintercept=1,linetype='dashed',colour='grey65')+geom_segment(aes(x=OR_low,xend=OR_high,yend=label),colour=teal,linewidth=.8)+geom_point(colour=burgundy,shape=16,size=3)+labs(title=paste0(outcomes[oc],' | Oestradiol'),x='Odds ratio (95% CI)',y=NULL)+theme_panel();save_panel(p4a,stem,6.25,2.7)
    panels<-list()
    for(st in c('post','peri','pre')) for(hm in c('testo','shbg')) {
      q<-series_for(b[outcome==oc & stratum==st & exposure==hm]);stopifnot(nrow(q[series=='SVMR: all'])==3L,nrow(q[series=='MVMR: all'])==3L)
      stem<-paste0('Fig4b_ROW_',oc,'_',st,'_',hm,'_A_only');note<-if(oc=='mixed'&&st=='peri') 'T2 exploratory: SVMR n=2; MVMR conditional testosterone F=6.82' else NULL
      pp<-forest(q,paste0(strata[st],' | ',hormones[hm]),stem,LIMITS[[paste(oc,st,hm,sep='__')]],note);save_panel(pp,stem);panels[[paste(st,hm)]]<-pp
    }
    if(requireNamespace('patchwork',quietly=TRUE)) {pp<-patchwork::wrap_plots(panels,ncol=2);save_panel(pp,paste0('Fig4b_',oc,'_six_panels'),12.5,10.95)}
  }
  # 4c: plot the observed BMI-unadjusted discovery fit exactly, not a pretend
  # re-fit after excluding rs630372. Full-discovery records, all 12 models.
  for(oc in names(outcomes)) for(st in c('post','peri','pre')) for(hm in c('testo','shbg')) {
    q<-copy(c4[outcome==oc&stratum==st&hormone==hm]);stopifnot(nrow(q)>0L,all(is.finite(q$exposure_beta)),all(is.finite(q$outcome_beta_aligned)))
    q[,`:=`(x=abs(exposure_beta),y=sign(exposure_beta)*outcome_beta_aligned,plot_class=ifelse(is_substantive,figure_cluster_label,as.character(cluster_class)))]
    q[,membership:=fcase(excluded_from_final_full_SVMR,'Excluded from final full SVMR',selected_for_SVMR,'Selected for cluster SVMR',is_substantive&high_prob,'Other high posterior',default='Other discovery SNP')]
    lines<-unique(q[is_substantive==TRUE,.(plot_class,cluster_mean)]);stopifnot(!anyDuplicated(lines$plot_class))
    lines[,`:=`(slope=cluster_mean,slope_source='MR-Clust component mean')]
    if(FIG4C_SLOPE_MODE=='cluster_IVW') {
      iv<-b[outcome==oc&stratum==st&exposure==hm&scope=='rediscovered_cluster'&analysis_family=='SVMR'&method=='Inverse variance weighted'&n_instruments>=4L]
      stopifnot(!anyDuplicated(iv$cluster_label));j<-match(lines$plot_class,iv$cluster_label);i<-which(!is.na(j));lines[i,`:=`(slope=iv$beta[j[i]],slope_source='Selected cluster IVW')]
    }
    lines[,`:=`(outcome=oc,stratum=st,hormone=hm)]
    fwrite(lines,file.path(out,paste0('Fig4c_',oc,'_',st,'_',hm,'_line_slopes.csv')))
    stem<-paste0('Fig4c_',oc,'_',st,'_',hm);record(q,stem)
    pal<-c(T1='#C77E69',T2='#4C927D',S1='#9272AD',Null='#999999',Junk='#BEBEBE');stopifnot(all(q$plot_class%in%names(pal)))
    p<-ggplot(q,aes(x=x,y=y))+geom_hline(yintercept=0,colour='grey75',linewidth=.4)+geom_segment(aes(x=pmax(0,x-exposure_se),xend=x+exposure_se,yend=y),colour='grey83',linewidth=.3)+geom_segment(aes(x=x,xend=x,y=y-outcome_se,yend=y+outcome_se),colour='grey83',linewidth=.3)+geom_abline(data=lines,aes(slope=slope,colour=plot_class,linetype=slope_source),intercept=0,linewidth=.8,show.legend=FALSE)+scale_linetype_manual(values=c('MR-Clust component mean'=if(FIG4C_SLOPE_MODE=='MRClust_mean') 'solid' else 'dashed','Selected cluster IVW'='solid'))+geom_point(aes(colour=plot_class,shape=membership),size=2.2,alpha=.9)+scale_colour_manual(values=pal)+scale_shape_manual(values=c('Selected for cluster SVMR'=16,'Other high posterior'=1,'Other discovery SNP'=1,'Excluded from final full SVMR'=4))+labs(title=paste(outcomes[oc],strata[st],hormones[hm],sep=' | '),x=expression(abs(hat(beta)[exposure])),y=expression(hat(beta)[EC]*sign(hat(beta)[exposure])),caption=if(hm=='shbg'&&st=='post') 'Discovery fit predates rs630372 exclusion; excluded SNP marked ×.' else if(FIG4C_SLOPE_MODE=='MRClust_mean') 'Fitted component slopes; outcome-informed exploratory selection.' else 'Selected IVW slopes (solid); discovery slopes (dashed).')+theme_panel()+theme(axis.title.y=element_text(face='bold'),legend.box='vertical',aspect.ratio=1);save_panel(p,stem,5.4,5.4)
  }
  # Fig5 HRT main MR panels and individual influence panels. No new MR.
  for(oc in names(outcomes)) for(hm in names(hormones)) {
    q<-series_for(h[outcome==oc&exposure==hm]);stem<-paste0('Fig5_HRT_',oc,'_',hm);pp<-forest(q,paste0(outcomes[oc],' | HRT | ',hormones[hm]),stem,subtitle='Small instrument sets; 3-exposure MVMR (n=6)');save_panel(pp,stem)
  }
  f<-rd('16_full_primary_action2.csv')[method%in%c('Inverse variance weighted','MV-IVW_random')]
  for(oc in names(outcomes)) for(gid in c('svmr_hrt_testo','mvmr3_hrt')) for(hm in if(gid=='svmr_hrt_testo') 'testo' else names(hormones)) {
    q<-loo[outcome==oc&group_id==gid&exposure==hm];ref<-f[outcome==oc&group_id==gid&exposure==hm];stopifnot(nrow(ref)==1L,nrow(q)==ref$n_instruments)
    d<-rbindlist(list(data.table(label='All instruments',OR=ref$OR,OR_low=ref$OR_low,OR_high=ref$OR_high,is_all=TRUE),q[,.(label=paste0('Omit ',removed_SNP),OR=OR_LOO,OR_low=OR_low_LOO,OR_high=OR_high_LOO,is_all=FALSE)]));d[,label:=factor(label,levels=rev(label))];d[,`:=`(outcome=oc,group_id=gid,exposure=hm)];stem<-paste0('Fig5_LOO_',oc,'_',gid,'_',hm);record(d,stem)
    p<-ggplot(d,aes(x=OR,y=label))+geom_vline(xintercept=1,colour='grey65',linetype='dashed')+geom_segment(aes(x=OR_low,xend=OR_high,yend=label),colour=teal,linewidth=.7)+geom_point(aes(shape=is_all,fill=is_all),colour=burgundy,size=3)+scale_shape_manual(values=c('TRUE'=23,'FALSE'=21))+scale_fill_manual(values=c('TRUE'=burgundy,'FALSE'='white'))+labs(title=paste(outcomes[oc],'HRT',hormones[hm],if(gid=='svmr_hrt_testo') 'SVMR LOO' else 'MVMR LOO',sep=' | '),x='Odds ratio (95% CI)',y=NULL)+theme_panel()+theme(legend.position='none');save_panel(p,stem,7,1.7+.43*nrow(d))
  }
  # Optional supplementary MR-PRESSO comparison (not required for main figure).
  pdat<-rd('16_PRESSO_raw_corrected_paired.csv')
  for(oc in names(outcomes)) {
    q<-pdat[outcome==oc];q[,label:=paste(group_id,exposure,sep=' | ')];q[,label:=factor(label,levels=rev(unique(label)))];z<-rbindlist(lapply(c('raw','corrected'),function(s) q[,.(label,OR=get(paste0('OR_',s)),OR_low=get(paste0('OR_low_',s)),OR_high=get(paste0('OR_high_',s)),specification=s)]));z[,y:=as.numeric(label)+ifelse(specification=='raw',.14,-.14)];stem<-paste0('Supp_PRESSO_',oc);record(z,stem)
    p<-ggplot(z,aes(x=OR,y=y,colour=specification))+geom_vline(xintercept=1,linetype='dashed',colour='grey65')+geom_segment(aes(x=OR_low,xend=OR_high,yend=y),linewidth=.7)+geom_point(size=2.8)+scale_colour_manual(values=c(raw='#999999',corrected=teal))+scale_y_continuous(breaks=seq_along(levels(z$label)),labels=levels(z$label))+labs(title=paste0(outcomes[oc],' | MR-PRESSO'),x='Odds ratio (95% CI)',y=NULL)+theme_panel();save_panel(p,stem,7.5,2.1+.45*nrow(q))
  }
  # Retain all plotted data, including unclipped intervals and figure provenance.
  # Factor columns must be converted to character before combining incompatible panels.
  audit<-lapply(audit,function(d) {for(nm in names(d)) if(is.factor(d[[nm]])) set(d,j=nm,value=as.character(d[[nm]]));d})
  fwrite(rbindlist(audit,fill=TRUE,use.names=TRUE),file.path(out,'17_exact_plotted_data.csv'),na='NA')
  writeLines(c('MR figures use Step16 final primary full MR and Step14 rediscovered cluster estimates.','4c scatter: previous BMI-unadjusted discovery membership, before rs630372 exclusion; not refitted.',paste('4c slope mode:',FIG4C_SLOPE_MODE),'All cluster estimates exploratory; weak T2 labelled. Actual clipped CI bounds remain in exported data.','Figure5 cross-stratum Tobit SNP-effect panel not regenerated; requires verified BMI-unadjusted per-stratum data and difference tests.','PDFs are vector outputs; SVG generated if svglite is available. Optional six-panel layout uses patchwork.'),file.path(out,'17_figure_notes.txt'))
  cat('Figure generation complete:',out,'\n')
})
