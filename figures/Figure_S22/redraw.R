suppressPackageStartupMessages({library(ggplot2);library(patchwork);library(grid);library(data.table);library(jsonlite);library(svglite);library(ragg);library(ggrepel)})
W<-'.'
FAM<-'Times New Roman'
pal<-c(Macrophage='#22A9B5',Monocyte='#F5A64B',CD8='#9878CF')
ink<-'#26333B'
update_geom_defaults('text',list(family=FAM));update_geom_defaults('label',list(family=FAM))
base<-theme_classic(base_family=FAM,base_size=8)+theme(axis.text=element_text(size=7.5,colour=ink),axis.title=element_text(size=8),axis.line=element_line(size=.25),axis.ticks=element_line(size=.25),plot.title=element_blank(),plot.subtitle=element_blank(),strip.background=element_blank(),strip.text=element_text(size=8,face='bold'),legend.title=element_text(size=7.5),legend.text=element_text(size=7),plot.tag=element_text(size=11,face='bold'),plot.margin=margin(6,6,5,6))
theme_set(base)
s<-fread(file.path(W,'S18/a_all_recurrent_LR_axes.tsv'))
source_nodes<-data.table(id=paste0('s_',c('Macrophage','Monocyte','CD8')),label=c('Macrophage','Monocyte','CD8'),x=0,y=c(8.5,1.1,3.0),type='cell',cell=c('Macrophage','Monocyte','CD8'))
lig_order<-c('HLA-DPB1','HLA-DRB1','HLA-DRA','HLA-DPA1','LGALS1','CCL5','S100A8')
lig_nodes<-data.table(id=paste0('l_',lig_order),label=lig_order,x=1.55,y=c(9.4,8.2,7,5.8,4.6,3,1.1),type='gene',cell=c(rep('Macrophage',5),'CD8','Monocyte'))
rec_order<-c('LAG3','CD69','CCRL2','CD68')
rec_nodes<-data.table(id=paste0('r_',rec_order),label=rec_order,x=3.25,y=c(7.6,4.6,3,1.1),type='gene',cell=c('Macrophage','Macrophage','CD8','Monocyte'))
target_nodes<-data.table(id=paste0('t_',c('CD8','Monocyte','Macrophage')),label=c('CD8','Monocyte','Macrophage'),x=4.9,y=c(7.4,3.8,1.9),type='cell',cell=c('CD8','Monocyte','Macrophage'))
nodes<-rbind(source_nodes,lig_nodes,rec_nodes,target_nodes)
edges<-rbind(s[,.(from=paste0('s_',source),to=paste0('l_',ligand_complex),colour_group=source)],s[,.(from=paste0('l_',ligand_complex),to=paste0('r_',receptor_complex),colour_group=source)],s[,.(from=paste0('r_',receptor_complex),to=paste0('t_',target),colour_group=source)])
edges<-unique(edges);edges<-merge(edges,nodes[,.(from=id,x,y)],by='from');edges<-merge(edges,nodes[,.(to=id,xend=x,yend=y)],by='to')
# Each segment denotes a database-supported interaction route retained by the recurrence rule.
pa<-ggplot()+geom_curve(data=edges,aes(x=x+.34,xend=xend-.30,y=y,yend=yend,colour=colour_group),curvature=.08,size=.7,alpha=.72,arrow=arrow(length=unit(1.5,'mm'),type='closed'))+
 geom_label(data=nodes[type=='gene'],aes(x,y,label=label,colour=cell),fill='white',label.size=.25,label.padding=unit(.8,'mm'),size=2.8)+
 geom_label(data=nodes[type=='cell'],aes(x,y,label=label,fill=cell),colour='white',fontface='bold',label.size=0,label.padding=unit(1.4,'mm'),size=2.85)+
 annotate('text',x=c(0,1.55,3.25,4.9),y=10.55,label=c('Sender','Ligand','Receptor','Receiver'),size=2.8,fontface='bold',family=FAM,colour=ink)+
 scale_colour_manual(values=pal,guide='none')+scale_fill_manual(values=pal,guide='none')+coord_cartesian(xlim=c(-.64,5.57),ylim=c(.25,11.0),clip='off')+theme_void(base_family=FAM)+theme(plot.margin=margin(10,7,2,7),plot.tag=element_text(size=11,face='bold',family=FAM))

a<-fread(file.path(W,'S18/b_all_3678_prior_tests.tsv'))
a[,receiver:=factor(receiver,levels=c('Macrophage','Monocyte','CD8'))]
sig<-a[FDR_all_receiver_ligands<.05]
pb<-ggplot(a,aes(rank,pearson,colour=receiver))+geom_hline(yintercept=0,size=.25,colour='#CBD5DC')+geom_line(size=.6)+
 geom_point(data=sig,shape=21,fill='white',stroke=.55,size=2.2)+
 geom_text_repel(data=sig[!(receiver=='CD8' & ligand=='GDF5')],aes(label=ligand),size=2.45,family=FAM,seed=20261114,nudge_x=.2,nudge_y=.007,max.overlaps=Inf,min.segment.length=0,segment.size=.25,box.padding=.3,point.padding=.2,show.legend=FALSE)+
 geom_segment(data=sig[receiver=='CD8' & ligand=='GDF5'],aes(x=1.08,xend=1.5,y=pearson+.002,yend=pearson+.012),size=.25,show.legend=FALSE)+
 geom_text(data=sig[receiver=='CD8' & ligand=='GDF5'],aes(x=1.6,y=pearson+.014,label=ligand),size=2.45,hjust=0,family=FAM,show.legend=FALSE)+
 facet_wrap(~receiver,ncol=1)+scale_x_log10(breaks=c(1,10,100,1000),labels=c('1','10','100','1,000'))+
 scale_colour_manual(values=pal,guide='none')+labs(x='Ligand rank',y='Cholesterol-program regulatory potential (r)')+
 theme(panel.spacing=unit(2.7,'mm'),axis.text.y=element_text(size=7),axis.title.y=element_text(margin=margin(r=5)))

c<-fread(file.path(W,'S18/c_all_seven_prior_hit_expression_coverage.tsv'))
c[,receiver:=factor(receiver,levels=c('Macrophage','Monocyte','CD8'))];setorder(c,receiver,ligand)
c[,row:=.N-seq_len(.N)+1]
pts<-rbind(c[,.(row=row+.10,donors=sender_donors,Layer='Best atlas sender')],c[,.(row=row-.10,donors=receptor_donors,Layer='Immune receiver')])
pc<-ggplot(c,aes(y=row))+geom_vline(xintercept=7,lty=2,size=.35,colour='#B9C3CA')+
 geom_segment(aes(x=sender_donors,xend=receptor_donors,y=row+.1,yend=row-.1),colour='#CBD5DC',size=.7)+
 geom_point(data=pts,aes(donors,row,fill=Layer,shape=Layer),size=2.8,colour='white',stroke=.3,inherit.aes=FALSE)+
 scale_fill_manual(values=c('Best atlas sender'='#F5A64B','Immune receiver'='#22A9B5'))+scale_shape_manual(values=c('Best atlas sender'=21,'Immune receiver'=22))+
 scale_x_continuous(limits=c(-.35,9.25),breaks=c(0,3,6,9),expand=expansion(mult=0))+
 scale_y_continuous(breaks=c$row,labels=paste0(c$ligand,'\n',as.character(c$receiver)),expand=expansion(add=.5))+
 labs(x='Donors meeting expression criterion',y=NULL,fill=NULL,shape=NULL)+
 theme(axis.line.y=element_blank(),axis.ticks.y=element_blank(),legend.position='bottom',legend.background=element_blank(),legend.box.background=element_blank(),legend.direction='vertical',legend.margin=margin(),legend.box.margin=margin(),axis.text.y=element_text(size=7.5,lineheight=.95),legend.key.height=unit(3.2,'mm'))

fig<-(pa/(pb|pc))+plot_layout(heights=c(1,1.18))+plot_annotation(tag_levels='a')

ggplot2::ggsave('Supplementary_Figure_S22.pdf',plot=fig,device=grDevices::cairo_pdf,width=210,height=245,units='mm',family='Times New Roman',bg='white')
