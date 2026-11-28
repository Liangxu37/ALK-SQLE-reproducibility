suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork);library(ComplexHeatmap);library(circlize);library(grid);library(jsonlite)})
args <- commandArgs(trailingOnly=TRUE)
P <- normalizePath(if(length(args)) args[1] else '.')
W <- file.path(P,'output')
dir.create(W,recursive=TRUE,showWarnings=FALSE)
Sys.setenv(OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1,MKL_NUM_THREADS=1)
F <- 'Times New Roman';teal <- '#22A9B5';orange <- '#F5A64B';purple <- '#9878CF'
pdfFonts(`Times New Roman`=pdfFonts('Times')[[1]])
groupcols <- c(ALK=orange,WT=teal)
lineages <- c('Macrophages'=teal,'Monocytes'='#7ACEC4','CD8 T'=purple,'CD4 T'=orange,'Treg'='#ED7899','NK / gd-like'='#7EAFDF','Mixed / cycling'='#C5C8CF')
patients <- c('AL02','AL03','AL04','AL08','AL11','AL05','AL06','AL10','AL12')
OUT <- setNames(file.path(W,'figures',c('Figure7','S6','S7')),c('Figure7','S6','S7'))
for(d in OUT)dir.create(file.path(d,'source_data'),recursive=TRUE,showWarnings=FALSE)
source_dirs <- c(Figure7=file.path(P,'data/Figure7'),S6=file.path(P,'data/S6'),S7=file.path(P,'data/S7'))
for(k in names(source_dirs))file.copy(list.files(source_dirs[[k]],full.names=TRUE),file.path(OUT[[k]],'source_data'),overwrite=TRUE)
file.copy(file.path(source_dirs[['Figure7']],'d_all92_donor_programs.tsv'),file.path(OUT[['S6']],'source_data/d_all92_donor_programs.tsv'),overwrite=TRUE)
rd <- function(k,n)fread(file.path(source_dirs[[k]],paste0(n,'.tsv')))
theme_set(theme_classic(base_size=8,base_family='Times New Roman')+theme(axis.text=element_text(size=7.5,colour='#38434B'),axis.title=element_text(size=8),axis.line=element_line(size=.3,colour='#56616A'),axis.ticks=element_line(size=.28),legend.text=element_text(size=7.3),legend.title=element_text(size=7.5),legend.key.size=unit(3,'mm'),legend.spacing=unit(1,'mm'),plot.margin=margin(4,4,4,4),strip.background=element_blank(),strip.text=element_text(size=7.7,face='plain'),plot.title=element_blank(),plot.subtitle=element_blank(),panel.spacing=unit(4,'mm')))
theme_update(plot.background=element_blank(),panel.background=element_blank(),legend.background=element_blank(),legend.key=element_blank())
update_geom_defaults('text',list(family=F))
rects <- list(); measure <- FALSE
record_rect <- function(id, extra=list()){
 if(!measure)return(invisible(NULL))
 lo<-deviceLoc(unit(0,'npc'),unit(0,'npc'),valueOnly=TRUE);hi<-deviceLoc(unit(1,'npc'),unit(1,'npc'),valueOnly=TRUE)
 rects[[length(rects)+1L]]<<-c(list(id=id,bbox_pt=unname(c(lo$x,lo$y,hi$x,hi$y)*72)),extra)
}
walk_vp <- function(x,path=''){
 out<-list()
 if(inherits(x,'vpTree')){out<-c(walk_vp(x$parent,path),walk_vp(x$children,paste(c(if(nzchar(path))path else NULL,x$parent$name),collapse='::')))}
 else if(inherits(x,'vpList'))for(ch in x)out<-c(out,walk_vp(ch,path))
 else if(inherits(x,'viewport'))out<-list(list(name=x$name,path=path))
 else if(is.list(x))for(ch in x)out<-c(out,walk_vp(ch,path))
 out
}
measure_axes <- function(id){
 if(!measure)return(invisible(NULL))
 grid.force();all<-walk_vp(current.vpTree());write_json(all,file.path(W,paste0('viewport_',id,'.json')),auto_unbox=TRUE,pretty=TRUE);all<-Filter(function(v)grepl(paste0('::outer_',id,'::'),paste0(v$path,'::'))&&grepl('^panel([.-])',v$name)&&!grepl('panel-area',v$name),all)
 # The deepest panel viewport names identify actual axes, not allocation cells.
 if(!length(all))stop('No measured axes: ',id)
 seen<-character();ii<-0L;first<-length(rects)+1L
 for(v in all){
  full<-paste(v$path,v$name,sep='::');upViewport(0);downViewport(do.call(vpPath,as.list(strsplit(sub('^ROOT::','',full),'::',fixed=TRUE)[[1]])))
  lo<-deviceLoc(unit(0,'npc'),unit(0,'npc'),valueOnly=TRUE);hi<-deviceLoc(unit(1,'npc'),unit(1,'npc'),valueOnly=TRUE)
  key<-paste(round(c(lo$x,lo$y,hi$x,hi$y)*72,3),collapse=',');if(key%in%seen)next
  seen<-c(seen,key);ii<-ii+1L;record_rect(paste0(id,'_',ii))
 }
 if(ii>1L){iiidx<-first:length(rects);rr<-rects[iiidx];rr<-rr[order(-vapply(rr,function(r)r$bbox_pt[4],numeric(1)),vapply(rr,function(r)r$bbox_pt[1],numeric(1)))];for(j in seq_along(rr))rr[[j]]$id<-paste0(id,'_',j);rects[iiidx]<<-rr}
 upViewport(0)
}
place_plot <- function(p,id,x,y,w,h,letter=id){
 pushViewport(viewport(name=paste0('outer_',id),x=unit(x,'mm'),y=unit(1,'npc')-unit(y,'mm'),width=unit(w,'mm'),height=unit(h,'mm'),just=c('left','top')))
 grid.draw(ggplotGrob(p));if(measure)measure_axes(id) else popViewport()
 if(nzchar(letter))grid.text(letter,x=unit(x+.5,'mm'),y=unit(1,'npc')-unit(y+.7,'mm'),just=c('left','top'),gp=gpar(fontfamily=F,fontsize=11,fontface='bold'))
}
manifest <- function(stem,w,h,groups=list(),notes=list()){
 write_json(list(schema_version=1L,backend='R Cairo final deviceLoc',figure=list(width_pt=w/25.4*72,height_pt=h/25.4*72),panels=rects,row_groups=groups,measurement_note='Actual axes/heatmap-body viewports measured on final Cairo export; hand-allocated outer panel boxes are not used as axes.',layout_notes=notes),paste0(stem,'_panel_layout.json'),pretty=TRUE,auto_unbox=TRUE,digits=NA)
}
export <- function(fun,dir,name,w,h,groups=list(),notes=list()){
 stem<-file.path(dir,name)
 measure<<-FALSE;svglite::svglite(paste0(stem,'.svg'),width=w/25.4,height=h/25.4,bg='white');fun();dev.off()
 rects<<-list();measure<<-TRUE;cairo_pdf(paste0(stem,'.pdf'),width=w/25.4,height=h/25.4,family=F,bg='white');fun();dev.off();manifest(stem,w,h,groups,notes)
 measure<<-FALSE;ragg::agg_png(paste0(stem,'_preview.png'),width=w,height=h,units='mm',res=300,background='white');fun();dev.off()
}

# All plotted quantities below are loaded from frozen plot-source tables.
u<-rd('Figure7','a_atlas_all_cells');ct<-rd('Figure7','b_donor_composition');cd<-rd('Figure7','c_CD8_TCR_embedding')
u[,lineage:=factor(lineage,levels=names(lineages))];ct[,lineage:=factor(lineage,levels=names(lineages))];ct[,patient_id:=factor(patient_id,levels=patients)]
clonecols<-c('Unpaired'='#E0E3E8','1'='#B7DCDD','2–4'=teal,'5–19'=purple,'20+'=orange)
cd[,clone_display:=factor(clone_display,levels=names(clonecols))]
pa<-ggplot(u,aes(UMAP_1,UMAP_2,colour=lineage))+geom_point(size=.17,shape=16,alpha=.8)+scale_colour_manual(values=lineages,drop=FALSE)+coord_equal()+labs(x='UMAP 1',y='UMAP 2',colour=NULL)+guides(colour=guide_legend(override.aes=list(size=1.8,alpha=1),ncol=3))+theme(axis.text=element_blank(),axis.ticks=element_blank(),legend.position='bottom',legend.margin=margin(0,0,0,0),legend.text=element_text(size=7.2))
pb<-ggplot(ct,aes(patient_id,fraction,fill=lineage))+geom_col(width=.82)+scale_fill_manual(values=lineages,drop=FALSE)+scale_y_continuous(labels=function(z)paste0(z*100,'%'),breaks=c(0,.5,1),expand=expansion(mult=c(0,.02)))+labs(x=NULL,y='Atlas cells')+theme(axis.text.x=element_text(angle=90,hjust=1,vjust=.5),legend.position='none')
pc<-ggplot(cd[order(clone_size_in_CD8)],aes(UMAP_1,UMAP_2,colour=clone_display))+geom_point(size=.32,shape=16,alpha=.85)+scale_colour_manual(values=clonecols,drop=FALSE)+coord_equal()+labs(x='UMAP 1',y='UMAP 2',colour='Cells / clone')+guides(colour=guide_legend(override.aes=list(size=1.7,alpha=1),nrow=1))+theme(axis.text=element_blank(),axis.ticks=element_blank(),legend.position='bottom',legend.margin=margin(0,0,0,0),legend.text=element_text(size=7.3))
order_tab<-rd('Figure7','de_shared_row_order');ids<-order_tab$module;heat<-rd('Figure7','d_all92_donor_programs')
comps<-c('Macrophage','Monocyte','CD8');samples<-as.vector(t(outer(comps,patients,paste,sep=':')))
# Explicit order is compartment then donor, exactly as in the frozen matrix.
samples<-unlist(lapply(comps,function(k)paste(k,patients,sep=':')))
zmat<-matrix(NA_real_,92,27,dimnames=list(ids,samples))
zmat[cbind(match(heat$module,ids),match(heat$sample,samples))]<-heat$row_z
e_tab<-rd('Figure7','e_pseudobulk_matrix');cm<-as.matrix(e_tab[match(ids,module),..comps]);rownames(cm)<-ids
core<-c('R-HSA-191273'='Cholesterol synthesis','R-HSA-1655829'='SREBP cholesterol control','R-HSA-8978868'='Fatty-acid metabolism','R-HSA-1482883'='DAG / TAG remodelling','R-HSA-556833'='Lipid metabolism','R-HSA-196108'='Fatty-acid beta-oxidation','R-HSA-1483257'='Phospholipid metabolism','R-HSA-1660662'='Glycosphingolipid metabolism')
coreids<-ids[ids%in%names(core)]
ps<-unique(heat[,.(sample,patient_id,group,compartment)])[match(samples,sample)]
hp<-list(direction='horizontal',title_position='topcenter',legend_width=unit(25,'mm'),title_gp=gpar(fontsize=7.3,fontfamily=F),labels_gp=gpar(fontsize=7.3,fontfamily=F))
hz<-colorRamp2(c(-2,0,2),c(purple,'white',teal));he<-colorRamp2(c(-2,0,2),c(teal,'white',orange))
ha<-function()HeatmapAnnotation(Group=ps$group,col=list(Group=groupcols),show_annotation_name=FALSE,show_legend=FALSE,simple_anno_size=unit(2,'mm'))
make_de<-function(){
 Heatmap(zmat[coreids,,drop=FALSE],name='Program z',col=hz,use_raster=FALSE,cluster_rows=FALSE,cluster_columns=FALSE,row_labels=unname(core[coreids]),row_names_side='left',row_names_gp=gpar(fontsize=7.3,fontfamily=F),row_names_max_width=unit(43,'mm'),column_split=factor(ps$compartment,levels=comps),cluster_column_slices=FALSE,column_title_gp=gpar(fontsize=7.5,fontfamily=F),column_labels=ps$patient_id,column_names_rot=90,column_names_gp=gpar(fontsize=6.6,fontfamily=F),column_gap=unit(1.5,'mm'),top_annotation=ha(),width=unit(70,'mm'),heatmap_legend_param=c(hp,list(at=c(-2,0,2))))+
 Heatmap(cm[coreids,,drop=FALSE],name='Signed -log10 P',col=he,na_col='#DFE4E8',use_raster=FALSE,cluster_rows=FALSE,cluster_columns=FALSE,show_row_names=FALSE,column_labels=c('Mac','Mono','CD8'),column_names_rot=90,column_names_gp=gpar(fontsize=7.2,fontfamily=F),width=unit(14,'mm'),heatmap_legend_param=c(hp,list(at=c(-2,0,2))))
}
fl<-rd('Figure7','f_nine_donor_localization');donorgrp<-unique(ct[,.(patient_id=as.character(patient_id),group)]);fl<-merge(fl,donorgrp,by='patient_id',sort=FALSE)
fl[,patient_id:=factor(patient_id,levels=rev(patients))];fl[,program:=factor(module,levels=c('R-HSA-191273','R-HSA-1655829','R-HSA-8978868','R-HSA-1482883'),labels=c('Cholesterol\nsynthesis','SREBP\nregulation','Fatty-acid\nmetabolism','DAG / TAG\nremodelling'))]
pf<-ggplot(fl,aes(difference,patient_id,colour=group))+geom_vline(xintercept=0,linetype='dashed',colour='#AAB3BA',size=.3)+geom_point(size=1.7)+facet_wrap(~program,ncol=2,scales='free_x')+scale_colour_manual(values=groupcols)+labs(x='Macrophage - CD8 score',y=NULL)+theme(legend.position='none',axis.line.y=element_blank(),axis.ticks.y=element_blank(),panel.spacing=unit(4,'mm'),axis.text=element_text(size=7.2),strip.text=element_text(size=7.5))
fn<-rd('Figure7','g_CD8_function_paired_donors');ft<-rd('Figure7','g_CD8_function_tests')
labs_g<-c('Bystander','Exhaustion','Tumor-specific','NeoAg-reactive','Cytotoxic')
pg<-ggplot(fn,aes(difference,y))+geom_vline(xintercept=0,colour='#ABB1BA',size=.35,linetype='dashed')+geom_point(aes(colour=group),size=1.7,alpha=.95)+geom_point(data=ft,aes(mean_expanded_minus_nonexpanded,y),shape=23,fill='#505864',colour='white',size=2.7,stroke=.3)+scale_colour_manual(values=groupcols)+scale_y_continuous(breaks=1:5,labels=labs_g,expand=expansion(add=.5))+labs(x='Expanded - non-expanded score',y=NULL)+theme(legend.position='none',axis.line.y=element_blank(),axis.ticks.y=element_blank())
rare<-rd('Figure7','h_depth50_rarefaction');rare[,patient_id:=factor(patient_id,levels=patients)]
ph<-ggplot(rare,aes(patient_id,mean,colour=group))+geom_linerange(aes(ymin=sampling_q025,ymax=sampling_q975),size=.65)+geom_point(size=2)+facet_wrap(~metric,nrow=1)+scale_colour_manual(values=groupcols)+scale_y_continuous(limits=c(0,50),breaks=c(0,25,50),expand=expansion(mult=c(.02,.02)))+labs(x=NULL,y='Clonotypes',colour=NULL)+theme(legend.position='bottom',legend.margin=margin(0,0,0,0),strip.text=element_text(size=8))
draw_f7<-function(){
 grid.newpage();place_plot(pa,'a',1,1,104,78);place_plot(pc,'c',106,1,103,78)
 place_plot(pb,'b',1,82,64,63)
 pushViewport(viewport(name='outer_de',x=unit(67,'mm'),y=unit(1,'npc')-unit(82,'mm'),width=unit(142,'mm'),height=unit(63,'mm'),just=c('left','top')))
 draw(make_de(),newpage=FALSE,background=NA,heatmap_legend_side='bottom',ht_gap=unit(2.5,'mm'),padding=unit(c(4,2,2,1),'mm'),merge_legends=TRUE)
 if(measure){for(i in 1:3)decorate_heatmap_body('Program z',{record_rect(paste0('d_',i))},column_slice=i);decorate_heatmap_body('Signed -log10 P',{record_rect('e_1')})};popViewport()
 grid.text('d',x=unit(67.5,'mm'),y=unit(1,'npc')-unit(82.7,'mm'),just=c('left','top'),gp=gpar(fontfamily=F,fontsize=11,fontface='bold'))
 grid.text('e',x=unit(188,'mm'),y=unit(1,'npc')-unit(82.7,'mm'),just=c('left','top'),gp=gpar(fontfamily=F,fontsize=11,fontface='bold'))
 place_plot(pf,'f',1,149,110,82);place_plot(pg,'g',113,149,96,82);place_plot(ph,'h',1,235,208,49)
}
# export(draw_f7,OUT[['Figure7']],'Figure7_optimized',210,285,groups=list(c('d_1','d_2','d_3'),c('d_1','e_1'),c('f_1','f_2'),c('f_3','f_4'),c('h_1','h_2')),notes=list(UMAP='Aspect ratios preserved; intentionally asymmetric axes rectangles.',core_program_selection='The same seven eligible programs from the eight-name set in the original script; R-HSA-556833 was absent there and remains absent. Complete92 backgrounds preserved in S6.',donor_point_panels='Facet f has free x scales to retain every original effect with donor labels; same original paired differences.',heatmap_width='d has three nine-donor blocks; e is intentionally narrower with three compartment columns; these use separate comparable groups.'))

# S6: two blocks of three pages; common frozen order, no new ordering or tests.
ma_tab<-rd('S6','panel_a_display_matrix');mb_tab<-rd('S6','panel_b_display_matrix');mc_tab<-rd('S6','panel_c_display_matrix')
ma<-as.matrix(ma_tab[match(ids,module),..comps]);mb<-as.matrix(mb_tab[match(ids,module),..comps]);contr<-c('Macrophage-CD8','Macrophage-Monocyte');mc<-as.matrix(mc_tab[match(ids,module),..contr])
loc<-rd('S6','c_all184_within_donor_localization');qq<-matrix(NA_real_,92,2,dimnames=list(ids,contr));qq[cbind(match(loc$module,ids),match(loc$contrast,contr))]<-loc$FDR_all184
fullnames<-setNames(order_tab$name,ids);pages<-split(seq_len(92),rep(1:3,c(31,31,30)))
wrapname<-function(z)vapply(z,function(x)paste(strwrap(x,width=56),collapse='\n'),character(1))
legend_s6<-list(direction='horizontal',title_position='topcenter',legend_width=unit(35,'mm'),title_gp=gpar(fontsize=8,fontfamily=F),labels_gp=gpar(fontsize=7.5,fontfamily=F))
make_s6<-function(k,block){
 ix<-pages[[k]];nm<-ids[ix]
 names_anno<-rowAnnotation(Program=anno_text(wrapname(fullnames[nm]),just='right',location=unit(1,'npc'),width=unit(90,'mm'),gp=gpar(fontsize=7.6,fontfamily=F)),show_annotation_name=FALSE,width=unit(90,'mm'))
 shared<-list(use_raster=FALSE,cluster_rows=FALSE,cluster_columns=FALSE,show_row_names=FALSE,left_annotation=names_anno,column_names_gp=gpar(fontsize=7.5,fontfamily=F),border=FALSE)
 if(block=='donor'){
  do.call(Heatmap,c(list(matrix=zmat[nm,,drop=FALSE],name='Program z',col=hz,row_labels=wrapname(fullnames[nm]),column_split=factor(ps$compartment,levels=comps),cluster_column_slices=FALSE,column_title_gp=gpar(fontsize=8,fontfamily=F),column_labels=ps$patient_id,column_names_rot=90,column_gap=unit(2,'mm'),top_annotation=ha(),width=unit(98,'mm'),heatmap_legend_param=c(legend_s6,list(at=c(-2,0,2)))),shared))
 }else{
  aa<-do.call(Heatmap,c(list(matrix=ma[ix,,drop=FALSE],name='ALK - WT score',col=colorRamp2(c(-.05,0,.05),c(teal,'white',orange)),row_labels=wrapname(fullnames[nm]),column_labels=c('Mac','Mono','CD8'),column_names_rot=0,width=unit(28,'mm'),heatmap_legend_param=c(legend_s6,list(at=c(-.05,0,.05)))),shared))
  bb<-Heatmap(mb[ix,,drop=FALSE],name='Signed -log10 P',col=colorRamp2(c(-2.5,0,2.5),c(teal,'white',orange)),na_col='#DFE4E8',use_raster=FALSE,cluster_rows=FALSE,cluster_columns=FALSE,show_row_names=FALSE,column_labels=c('Mac','Mono','CD8'),column_names_rot=0,column_names_gp=gpar(fontsize=7.5,fontfamily=F),width=unit(28,'mm'),heatmap_legend_param=c(legend_s6,list(at=c(-2.5,0,2.5))))
  cc<-Heatmap(mc[ix,,drop=FALSE],name='Mac - comparator',col=colorRamp2(c(-.16,-.04,0,.04,.16),c('#7150AE','#B6A3DE','white','#77CEC3',teal)),use_raster=FALSE,cluster_rows=FALSE,cluster_columns=FALSE,show_row_names=FALSE,column_labels=c('CD8','Mono'),column_names_rot=0,column_names_gp=gpar(fontsize=7.5,fontfamily=F),width=unit(22,'mm'),heatmap_legend_param=c(legend_s6,list(at=c(-.16,-.04,0,.04,.16))),cell_fun=function(j,i,x,y,w,h,fill){if(qq[ix[i],j]<.05)grid.points(x,y,pch=16,size=unit(.7,'mm'),gp=gpar(col='#47525B'))})
  aa+bb+cc
 }
}
draw_s6<-function(k,block){
 grid.newpage();draw(make_s6(k,block),newpage=FALSE,background=NA,heatmap_legend_side='bottom',ht_gap=unit(5,'mm'),padding=unit(c(if(block=='donor')8 else 25,5,7,5),'mm'),merge_legends=TRUE,show_heatmap_legend=block=='donor')
 if(block=='donor'){
  if(measure)for(i in 1:3)decorate_heatmap_body('Program z',{record_rect(paste0('z_',i))},column_slice=i)
  grid.text('d',x=unit(3,'mm'),y=unit(1,'npc')-unit(2,'mm'),just=c('left','top'),gp=gpar(fontfamily=F,fontsize=11,fontface='bold'))
 }else{
  nms<-c('ALK - WT score','Signed -log10 P','Mac - comparator')
  for(j in 1:3)decorate_heatmap_body(nms[j],{if(measure)record_rect(letters[j]);grid.text(letters[j],x=unit(0,'npc'),y=unit(1,'npc')+unit(1,'mm'),just=c('left','bottom'),gp=gpar(fontsize=11,fontface='bold',fontfamily=F))})
  common<-list(direction='horizontal',title_position='topcenter',legend_width=unit(44,'mm'),title_gp=gpar(fontsize=8,fontfamily=F),labels_gp=gpar(fontsize=7.5,fontfamily=F))
  lg<-packLegend(do.call(Legend,c(list(title=nms[1],col_fun=colorRamp2(c(-.05,0,.05),c(teal,'white',orange)),at=c(-.05,0,.05)),common)),do.call(Legend,c(list(title=nms[2],col_fun=colorRamp2(c(-2.5,0,2.5),c(teal,'white',orange)),at=c(-2.5,0,2.5)),common)),do.call(Legend,c(list(title=nms[3],col_fun=colorRamp2(c(-.16,-.04,0,.04,.16),c('#7150AE','#B6A3DE','white','#77CEC3',teal)),at=c(-.16,-.04,0,.04,.16)),common)),direction='horizontal',gap=unit(9,'mm'))
  draw(lg,x=unit(.5,'npc'),y=unit(10,'mm'),just=c('center','center'))
 }
}
for(block in c('donor','evidence'))for(k in 1:3){
 fn<-local({kk<-k;bb<-block;function()draw_s6(kk,bb)})
 nm<-paste0('S6_',block,'_page',k)
 export(fn,OUT[['S6']],nm,210,245,groups=if(block=='donor')list(c('z_1','z_2','z_3')) else list(c('a','b'),c('b','c')),notes=list(original_rows=pages[[k]],frozen_row_order=TRUE,block=block,column_width_note='Evidence panels a,b have3 columns and width28 mm each; c has2 columns and width22 mm. Shared top/bottom tested; width equality is relevant to a,b only.'))
}
measure<-FALSE;cairo_pdf(file.path(OUT[['S6']],'Supplementary_Figure_S6_all6pages.pdf'),width=210/25.4,height=245/25.4,family=F,bg='white',onefile=TRUE)
for(block in c('donor','evidence'))for(k in 1:3)draw_s6(k,block)
dev.off()

# S7 reuses already exported ranks, clone-size fractions and resampling quantiles.
met<-rd('S7','a_all9_donor_RNA_TCR_coverage');cov<-rd('S7','a_coverage_plot_values');bins<-rd('S7','b_paired_clone_composition');clones<-rd('S7','c_all1904_clonotype_rank_abundance');extra<-rd('S7','d_all7_depth50_additional_metrics')
met[,patient_id:=factor(patient_id,levels=rev(patients))];cov[,patient_id:=factor(patient_id,levels=rev(patients))]
sa<-ggplot(met,aes(y=patient_id))+geom_segment(aes(x=paired_TCR_cells,xend=RNA_CD8,yend=patient_id),colour='#B8C8D0',size=.8)+geom_point(data=cov,aes(x=cells,shape=measurement,fill=measurement),size=2.4,colour='#4C5B65',stroke=.4)+scale_shape_manual(values=c('RNA CD8'=21,'Paired TCR'=21))+scale_fill_manual(values=c('RNA CD8'='white','Paired TCR'=purple))+scale_x_log10(breaks=c(10,50,200,1000,3000),labels=c('10','50','200','1,000','3,000'),limits=c(6,3000))+labs(x='Cells per donor',y=NULL,shape=NULL,fill=NULL)+theme(legend.position='bottom',axis.line.y=element_blank(),axis.ticks.y=element_blank())
bins[,patient_id:=factor(patient_id,levels=patients)];bins[,clone_bin:=factor(clone_bin,levels=c('1','2–4','5–9','10–19','20+'))]
sb<-ggplot(bins,aes(patient_id,fraction,fill=clone_bin))+geom_col(width=.78)+scale_y_continuous(labels=function(x)paste0(round(x*100),'%'),breaks=c(0,.5,1),expand=expansion(mult=c(0,.02)))+scale_fill_manual(values=c('1'='#B5E3E3','2–4'=teal,'5–9'='#7EAFDF','10–19'=purple,'20+'=orange),drop=FALSE)+labs(x=NULL,y='Paired CD8 cells',fill='Cells / clone')+theme(axis.text.x=element_text(angle=90,vjust=.5,hjust=1),legend.position='bottom',legend.text=element_text(size=7.3))+guides(fill=guide_legend(nrow=1,title.position='top'))
clones[,patient_id:=factor(patient_id,levels=patients)]
sc<-ggplot(clones,aes(rank,fraction,colour=group))+geom_line(size=.45)+geom_point(data=clones[rank==1],size=1.7)+facet_wrap(~patient_id,ncol=3)+scale_colour_manual(values=groupcols,name=NULL)+scale_x_log10(breaks=c(1,10,100),labels=c('1','10','100'))+scale_y_log10(breaks=c(.001,.01,.1,1),labels=c('0.1%','1%','10%','100%'),limits=c(.0005,1))+labs(x='Clonotype rank',y='Paired CD8 cells')+theme(panel.spacing=unit(4,'mm'),legend.position='right',strip.text=element_text(size=8))
extra[,patient_id:=factor(patient_id,levels=patients)];extra[,metric_label:=factor(metric_label,levels=c('Simpson concentration','Cells in clones ≥2','Cells in clones ≥5','Largest-clone fraction'))]
sd<-ggplot(extra,aes(patient_id,mean,colour=group))+geom_linerange(aes(ymin=sampling_q025,ymax=sampling_q975),size=.6)+geom_point(size=1.9)+facet_wrap(~metric_label,ncol=2)+scale_colour_manual(values=groupcols)+scale_y_continuous(limits=c(0,1),breaks=c(0,.5,1),labels=c('0','0.5','1'))+labs(x=NULL,y='Value at 50 paired cells')+theme(legend.position='none',strip.text=element_text(size=8),panel.spacing=unit(4,'mm'))
draw_s7<-function(){grid.newpage();place_plot(sa,'a',1,1,100,78);place_plot(sb,'b',104,1,105,78);place_plot(sc,'c',1,83,208,118);place_plot(sd,'d',1,205,208,79)}
export(draw_s7,OUT[['S7']],'Supplementary_Figure_S7_optimized',210,285,groups=list(c('c_1','c_2','c_3'),c('c_4','c_5','c_6'),c('c_7','c_8','c_9'),c('d_1','d_2'),c('d_3','d_4')),notes=list(all_original_values=TRUE,observed_donors=9,standardized_donors=7))

stopifnot(nrow(u)==49879,nrow(cd)==8181,sum(cd$paired_TCR)==4921,length(ids)==92,length(coreids)==7,nrow(fl)==36,nrow(fn)==35,nrow(ft)==5,nrow(rare)==14,nrow(clones)==1904,nrow(extra)==28,sum(met$RNA_CD8)==8181,sum(met$paired_TCR_cells)==4921)

for(i in 1:3) {file.copy(file.path(OUT[['S6']],paste0('S6_donor_page',i,'.pdf')),file.path(W,paste0('S',12+i,'.pdf')),overwrite=TRUE); file.copy(file.path(OUT[['S6']],paste0('S6_evidence_page',i,'.pdf')),file.path(W,paste0('S',15+i,'.pdf')),overwrite=TRUE)}
file.copy(file.path(OUT[['S7']],'Supplementary_Figure_S7_optimized.pdf'),file.path(W,'S20.pdf'),overwrite=TRUE)
