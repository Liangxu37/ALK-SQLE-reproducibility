suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork);library(ggrepel);library(ComplexHeatmap);library(circlize);library(grid);library(jsonlite)})
Sys.setenv(OMP_NUM_THREADS=2,OPENBLAS_NUM_THREADS=2,MKL_NUM_THREADS=2)
set.seed(20261105)
args <- commandArgs(trailingOnly=TRUE)
root <- normalizePath(if(length(args)) args[1] else '.')
pdfFonts(`Times New Roman`=pdfFonts('Times')[[1]])
update_geom_defaults('text',list(family='Times New Roman'))
update_geom_defaults('label',list(family='Times New Roman'))
res <- file.path(root,'data/S21')
out <- file.path(root,'output/S21_source')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
dir.create(file.path(out,'source_data'),showWarnings=FALSE)
cairo_pdf(file=file.path(out,'figure_metric_canvas.pdf'),width=183/25.4,height=245/25.4,family='Times New Roman')
read <- function(f) if(grepl('gz$',f)) fread(cmd=paste('gzip -dc --',shQuote(file.path(res,f)))) else fread(file.path(res,f))
src <- function(d,name) fwrite(d,file.path(out,'source_data',paste0(name,'.tsv')),sep='\t')
teal <- '#22A9B5'; orange <- '#F5A64B'; purple <- '#9878CF'
groups <- c(ALK=orange,WT=teal)
lineages <- c('Macrophages'='#22A9B5','Monocytes'='#7ACEC4','CD8 T'='#9878CF','CD4 T'='#F5A64B','Treg'='#ED7899','NK / gd-like'='#7EAFDF','Mixed / cycling'='#C5C8CF')
font <- 'Times New Roman'

capture_device <- function(width,height) cairo_pdf(file=file.path(out,'figure_layout_capture.pdf'),width=width,height=height,family=font)
base <- theme_classic(base_size=6.4,base_family=font)+theme(axis.line=element_line(size=.28,colour='#444444'),axis.ticks=element_line(size=.28),axis.text=element_text(size=5.8,colour='#444444'),axis.title=element_text(size=6.3),plot.title=element_text(size=7,face='bold'),plot.subtitle=element_text(size=5.7,colour='#555555'),legend.title=element_text(size=5.8),legend.text=element_text(size=5.6),legend.key.size=unit(2.5,'mm'),legend.spacing=unit(1,'mm'),plot.margin=margin(3,3,3,3),strip.background=element_blank(),strip.text=element_text(size=6,face='bold'),plot.tag=element_text(size=8,face='bold'),plot.tag.position=c(0,1))
theme_set(base)
colorbar <- function(...) guide_colourbar(raster=FALSE,...)
save_plot <- function(p,name,w=183,h=240){

 svglite::svglite(file.path(out,paste0(name,'.svg')),width=w/25.4,height=h/25.4,bg='white');print(p);dev.off()
 cairo_pdf(file.path(out,paste0(name,'.pdf')),width=w/25.4,height=h/25.4,family=font,bg='white');print(p);dev.off()
 ragg::agg_png(file.path(out,paste0(name,'_preview.png')),width=w,height=h,units='mm',res=180,background='white');print(p);dev.off()
}
md <- read('cell_analysis_metadata.tsv.gz')
fullu <- fread(cmd=paste('gzip -dc --',shQuote(file.path(res,'full_UMAP_coordinates.tsv.gz'))))
u <- merge(md,fullu,by='cell_id',sort=FALSE)
stopifnot(nrow(u)==49879,!anyDuplicated(u$cell_id))
u[,lineage:='Mixed / cycling']
u[compartment_v8=='Macrophage',lineage:='Macrophages'];u[compartment_v8=='Monocyte',lineage:='Monocytes']
u[grepl('^CD4',state),lineage:='CD4 T'];u[grepl('^Treg$',state),lineage:='Treg'];u[grepl('^NK',state),lineage:='NK / gd-like'];u[primary_CD8==TRUE,lineage:='CD8 T']
u[,lineage:=factor(lineage,levels=names(lineages))]
src(u,'a_atlas_all_cells')
p_a <- ggplot(u[sample(.N)],aes(UMAP_1,UMAP_2,colour=lineage))+geom_point(size=.14,shape=16,alpha=.8)+scale_colour_manual(values=lineages,drop=FALSE)+coord_equal()+labs(title='T/NK–myeloid atlas',subtitle='49,879 cells · 9 donors',x='UMAP 1',y='UMAP 2',colour=NULL)+guides(colour=guide_legend(override.aes=list(size=1.4,alpha=1),ncol=2))+theme(axis.text=element_blank(),axis.ticks=element_blank(),legend.position='bottom',legend.margin=margin(0,0,0,0),legend.box.spacing=unit(0,'mm'))
ct <- u[,.(cells=.N),by=.(patient_id,group,lineage)];ct[,fraction:=cells/sum(cells),by=patient_id]
patients <- c('AL02','AL03','AL04','AL08','AL11','AL05','AL06','AL10','AL12')
ct[,patient_id:=factor(patient_id,levels=patients)];src(ct,'b_donor_composition')
p_b <- ggplot(ct,aes(patient_id,fraction,fill=lineage))+geom_col(width=.8)+scale_fill_manual(values=lineages,drop=FALSE)+scale_y_continuous(labels=function(z)paste0(z*100,'%'),expand=expansion(mult=c(0,.02)),breaks=c(0,.5,1))+labs(title='Donor-resolved composition',x=NULL,y='Cells within analysed atlas')+theme(axis.text.x=element_text(angle=90,hjust=1,vjust=.5),legend.position='none')
cd <- read('CD8_programs_and_clonotypes.tsv.gz');tu <- read('t_scope_UMAP.tsv.gz');cd <- merge(cd,tu,by='cell_id',sort=FALSE)
cd[,clone_display:=factor(ifelse(!paired_TCR,'Unpaired',ifelse(clone_size_in_CD8==1,'1',ifelse(clone_size_in_CD8<5,'2–4',ifelse(clone_size_in_CD8<20,'5–19','20+')))),levels=c('Unpaired','1','2–4','5–19','20+'))]
src(cd[,.(cell_id,patient_id,group,state,UMAP_1,UMAP_2,paired_TCR,clone_uid,clone_size_in_CD8,clone_display)],'c_CD8_TCR_embedding')
clonecols <- c('Unpaired'='#E0E3E8','1'='#B7DCDD','2–4'=teal,'5–19'=purple,'20+'=orange)
p_c <- ggplot(cd[order(clone_size_in_CD8)],aes(UMAP_1,UMAP_2,colour=clone_display))+geom_point(size=.25,shape=16,alpha=.85)+scale_colour_manual(values=clonecols,drop=FALSE)+coord_equal()+labs(title='CD8 clonal architecture',subtitle='8,181 RNA cells · 4,921 paired TCR',x='UMAP 1',y='UMAP 2',colour='Cells / clone')+guides(colour=guide_legend(override.aes=list(size=1.3,alpha=1),nrow=1))+theme(axis.text=element_blank(),axis.ticks=element_blank(),legend.position='bottom',legend.box.spacing=unit(0,'mm'))

# One row is one frozen Reactome program; columns are donor means.
mods <- read('module_coverage.tsv');lip <- mods[family=='Reactome_lipid_metabolism']
ps <- read('patient_compartment_program_scores.tsv')[compartment_v8%in%c('Macrophage','Monocyte','CD8')]
ps[,compartment_v8:=factor(compartment_v8,levels=c('Macrophage','Monocyte','CD8'))]
ps[,patient_id:=factor(patient_id,levels=patients)];setorder(ps,compartment_v8,patient_id)
mat <- t(as.matrix(ps[,lip$module,with=FALSE]));colnames(mat)<-paste(ps$compartment_v8,ps$patient_id,sep=':')
zmat <- t(scale(t(mat)));stopifnot(all(is.finite(zmat)))
tree <- hclust(dist(zmat),method='ward.D2');ord <- tree$order
rownames(zmat)<-lip$module
heat <- data.table(module=rep(rownames(mat),ncol(mat)),sample=rep(colnames(mat),each=nrow(mat)),mean_score=as.vector(mat),row_z=as.vector(zmat))
heat <- merge(heat,data.table(sample=colnames(mat),patient_id=ps$patient_id,group=ps$group,compartment=ps$compartment_v8),by='sample')
src(heat,'d_all92_donor_programs');src(data.table(row=seq_along(ord),module=lip$module[ord],name=lip$name[ord]),'de_shared_row_order')
cam <- read('immune_pseudobulk_CAMERA_lipid_and_CD8.tsv')[family=='Reactome_lipid_metabolism']
cam[,signed_log10P:=ifelse(Direction=='Up',1,-1)*-log10(PValue)]
cm <- matrix(NA_real_,nrow=nrow(lip),ncol=3,dimnames=list(lip$module,c('Macrophage','Monocyte','CD8')))
for(i in seq_len(nrow(cam)))cm[cam$module[i],cam$compartment[i]]<-cam$signed_log10P[i]
src(cam,'e_pseudobulk_CAMERA_all');src(data.table(module=rownames(cm),cm,check.names=FALSE),'e_pseudobulk_matrix')
selected <- c('R-HSA-191273'='Cholesterol synthesis','R-HSA-1655829'='SREBP cholesterol control','R-HSA-8978868'='Fatty-acid metabolism','R-HSA-1482883'='DAG / TAG remodelling','R-HSA-556833'='Lipid metabolism','R-HSA-196108'='Fatty-acid beta-oxidation','R-HSA-1483257'='Phospholipid metabolism','R-HSA-1660662'='Glycosphingolipid metabolism')
selected<-selected[names(selected)%in%lip$module]
idx<-match(names(selected),lip$module)
top <- HeatmapAnnotation(Cell=as.character(ps$compartment_v8),Group=ps$group,col=list(Cell=c(Macrophage=teal,Monocyte='#7ACEC4',CD8=purple),Group=groups),show_annotation_name=FALSE,show_legend=FALSE,simple_anno_size=unit(1.5,'mm'),gap=unit(.4,'mm'))
mark <- rowAnnotation(labels=anno_mark(at=idx,labels=unname(selected),which='row',side='left',labels_gp=gpar(fontsize=5.8,fontfamily=font),link_gp=gpar(col='#9EA4AD',lwd=.5),padding=unit(1.5,'mm')),width=unit(38,'mm'))
hc <- colorRamp2(c(-2,0,2),c('#9878CF','#FFFFFF','#22A9B5'))
cp <- colorRamp2(c(-2,0,2),c('#9878CF','#FFFFFF','#F5A64B'))
make_heatmap <- function(full_labels=FALSE){
 Heatmap(zmat,name='Program z',col=hc,use_raster=FALSE,cluster_rows=tree,row_dend_width=unit(8,'mm'),show_row_dend=TRUE,show_row_names=full_labels,row_labels=lip$name,row_names_gp=gpar(fontsize=5.8,fontfamily=font),left_annotation=if(full_labels)NULL else mark,cluster_columns=FALSE,column_split=ps$compartment_v8,cluster_column_slices=FALSE,column_title_gp=gpar(fontsize=6.8,fontfamily=font,fontface='bold'),top_annotation=top,column_labels=as.character(ps$patient_id),column_names_gp=gpar(fontsize=5.6,fontfamily=font),column_names_rot=90,column_gap=unit(2,'mm'),border=FALSE,width=unit(if(full_labels)80 else 83,'mm'),heatmap_legend_param=list(direction='horizontal',title_position='leftcenter',legend_width=unit(28,'mm'),title_gp=gpar(fontsize=5.8,fontfamily=font),labels_gp=gpar(fontsize=5.5,fontfamily=font),at=c(-2,0,2)))+
 Heatmap(cm,name='Signed −log10 P',col=cp,na_col='#E4E4E4',use_raster=FALSE,cluster_rows=FALSE,cluster_columns=FALSE,show_row_names=FALSE,column_labels=c('Mac','Mono','CD8'),column_names_rot=90,column_names_gp=gpar(fontsize=5.6,fontfamily=font),column_title='e  ALK / WT',column_title_gp=gpar(fontsize=6.8,fontfamily=font,fontface='bold'),width=unit(13,'mm'),heatmap_legend_param=list(direction='horizontal',title_position='leftcenter',legend_width=unit(28,'mm'),title_gp=gpar(fontsize=5.8,fontfamily=font),labels_gp=gpar(fontsize=5.5,fontfamily=font),at=c(-2,0,2)))
}
ht <- make_heatmap(FALSE)
hg <- grid.grabExpr({draw(ht,heatmap_legend_side='bottom',merge_legends=TRUE,padding=unit(c(1,1,2,1),'mm'));grid.text('d',x=unit(1,'mm'),y=unit(1,'npc')-unit(1,'mm'),just=c('left','top'),gp=gpar(fontsize=8,fontface='bold',fontfamily=font))},width=183/25.4,height=100/25.4,device=capture_device)
p_de <- wrap_elements(full=hg)

loc <- read('within_patient_lipid_localization_values.tsv');lt <- read('within_patient_lipid_localization_tests.tsv')
fmods<-c('R-HSA-191273','R-HSA-1655829','R-HSA-8978868','R-HSA-1482883')
flabel<-c('Cholesterol synthesis','SREBP regulation','Fatty-acid metabolism','DAG / TAG remodelling')
fl<-merge(loc[contrast=='Macrophage-CD8'&module%in%fmods],lt[contrast=='Macrophage-CD8',.(module,FDR_all184,paired_difference)],by='module')
fl[,program:=factor(module,levels=rev(fmods),labels=rev(flabel))];fl[,patient_id:=factor(patient_id,levels=patients)];src(fl,'f_nine_donor_localization')
p_f<-ggplot(fl,aes(patient_id,program,fill=difference))+geom_tile(colour='white',size=.4)+scale_fill_gradient2(low=purple,mid='white',high=teal,midpoint=0,name='Mac − CD8',guide=colorbar(barwidth=unit(22,'mm'),barheight=unit(2,'mm'),title.position='left'))+labs(title='Lipid-program localization',subtitle='9 matched donors · q = 0.011 for each program',x=NULL,y=NULL)+theme(axis.line=element_blank(),axis.ticks=element_blank(),axis.text.x=element_text(angle=90,vjust=.5,hjust=1),legend.position='bottom',legend.margin=margin(0,0,0,0),legend.box.spacing=unit(0,'mm'))
fn<-read('CD8_expanded_function_eligibility.tsv')[eligible_paired_state_comparison==TRUE]
ft<-read('CD8_expanded_function_paired_tests.tsv')
fm<-c('IMMUNE_CYTOTOXIC','IMMUNE_T04R006','IMMUNE_T04R007','IMMUNE_T04R005','IMMUNE_T04R008')
labels<-c('Cytotoxic','NeoAg-reactive','Tumor-specific','Exhaustion','Bystander')
fn[,program:=factor(module,levels=rev(fm),labels=rev(labels))];ft[,program:=factor(module,levels=rev(fm),labels=rev(labels))]
fn[,offset:=(match(patient_id,sort(unique(patient_id)))-4)*.075]
fn[,y:=as.numeric(program)+offset];ft[,y:=as.numeric(program)]
src(fn,'g_CD8_function_paired_donors');src(ft,'g_CD8_function_tests')
p_g<-ggplot(fn,aes(difference,y))+geom_vline(xintercept=0,colour='#ABB1BA',size=.35,linetype='dashed')+geom_point(aes(colour=group),size=.9,alpha=.9)+geom_point(data=ft,aes(mean_expanded_minus_nonexpanded,y),shape=23,fill='#505864',colour='white',size=2,stroke=.3)+scale_colour_manual(values=groups)+scale_y_continuous(breaks=1:5,labels=rev(labels),expand=expansion(add=.5))+labs(title='Expanded-clone functional programs',subtitle='7 paired donors · diamonds, donor mean',x='Expanded − non-expanded score',y=NULL)+theme(legend.position='none',axis.line.y=element_blank(),axis.ticks.y=element_blank())
rare<-read('CD8_repertoire_primary_depth50.tsv')[metric%in%c('richness','effective_clones')]
rare[,metric:=factor(metric,levels=c('richness','effective_clones'),labels=c('Clonotype richness','Effective clonotypes'))]
rare[,patient_id:=factor(patient_id,levels=patients)];src(rare,'h_depth50_rarefaction')
p_h<-ggplot(rare,aes(patient_id,mean,colour=group))+geom_linerange(aes(ymin=sampling_q025,ymax=sampling_q975),size=.6)+geom_point(size=1.5)+facet_wrap(~metric,nrow=1)+scale_colour_manual(values=groups)+scale_y_continuous(limits=c(0,50),breaks=c(0,25,50),expand=expansion(mult=c(.02,.02)))+labs(title='Depth-standardized CD8 repertoire',subtitle='50 paired cells / donor · 1,000 resamples · 7 donors',x=NULL,y='Clonotypes',colour=NULL)+theme(legend.position='right',axis.text.x=element_text(size=5.8),strip.text=element_text(size=6.2),legend.key.height=unit(3,'mm'))

toprow <- (p_a+labs(tag='a') | p_b+labs(tag='b') | p_c+labs(tag='c'))+plot_layout(widths=c(1.12,.92,1.05))
bottomrow <- (p_f+labs(tag='f') | p_g+labs(tag='g'))+plot_layout(widths=c(1.02,1))
capture_plot <- function(p,h) wrap_elements(full=grid.grabExpr(print(p),width=183/25.4,height=h/25.4,device=capture_device))
fig <- capture_plot(toprow,53) / p_de / capture_plot(bottomrow,49) / capture_plot(p_h+labs(tag='h'),35) + plot_layout(heights=c(1.05,2.05,.98,.68))
svglite::svglite(file.path(out,'atlas_source.svg'),width=183/25.4,height=245/25.4,bg='white');print(fig);dev.off()
