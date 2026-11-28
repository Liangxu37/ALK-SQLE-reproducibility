suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork);library(ggrepel);library(grid);library(jsonlite);library(svglite);library(ragg)})
pal <- c(teal='#22A9B5',orange='#F5A64B',purple='#9878CF',neutral='#FAF9F5',missing='#CFD4D6',ink='#26333B',gray='#BCC6CA')
dircols <- c(activate=unname(pal['orange']),inhibit=unname(pal['teal']))
T <- function() theme_classic(base_size=7,base_family='Times New Roman')+theme(
 axis.line=element_line(size=.25,colour=pal['ink']),axis.ticks=element_line(size=.22,colour=pal['ink']),
 axis.text=element_text(size=6.3,colour=pal['ink']),axis.title=element_text(size=7),
 plot.title=element_text(size=7,face='bold',hjust=.5),plot.subtitle=element_blank(),
 plot.tag=element_text(size=9,face='bold',family='Times New Roman'),plot.tag.position=c(0,1),
 legend.text=element_text(size=6.1),legend.title=element_text(size=6.3),legend.key.size=unit(2.8,'mm'),
 legend.box.spacing=unit(1,'mm'),legend.spacing.x=unit(1.2,'mm'),legend.spacing.y=unit(.4,'mm'),
 legend.margin=margin(1,1,1,1),legend.position='bottom',
 strip.background=element_blank(),strip.text=element_text(size=6.4),
 panel.grid=element_blank(),plot.margin=margin(4,4,3,4),plot.background=element_rect(fill='white',colour=NA))
cb <- function(w=25,h=2) guide_colourbar(raster=FALSE,barwidth=unit(w,'mm'),barheight=unit(h,'mm'),title.position='top',title.hjust=.5)

SS<-'S3'
read_s<-function(dir,name) fread(file.path(dir,name))
cov <- read_s(SS,'panel_a_all13_KO_screen_coverage.tsv')
cov[,plotrow:=factor(contrast,levels=rev(contrast))]
cross <- read_s(SS,'panel_b_all_matched_cross_study_gene_effects.tsv')
cs <- read_s(SS,'panel_b_all_six_comparison_summary.tsv')
ph <- read_s(SS,'panel_c_all36143_gene_human_tests.tsv')
qlab <- read_s(SS,'panel_c_label_rules_and_values.tsv')
stopifnot(nrow(cov)==13,nrow(cross)==1790,nrow(ph)==36143,uniqueN(cross$Emmer_contrast)==6)
al <- melt(cov,id.vars=c('contrast','label','plotrow','n_genes'),measure.vars=c('increase_FDR05','decrease_FDR05'),variable.name='direction',value.name='n')
al[,signed_n:=ifelse(direction=='increase_FDR05',n,-n)]
sa1 <- ggplot(cov,aes(n_genes,plotrow))+geom_col(fill=pal['purple'],width=.63)+
 geom_text(aes(label=format(n_genes,big.mark=',')),hjust=-.15,size=2.3)+
 scale_x_continuous(limits=c(0,3200),breaks=c(0,1000,2000,3000),labels=c('0','1,000','2,000','3,000'))+
 scale_y_discrete(labels=setNames(cov$label,cov$contrast))+
 labs(x='Measured genes',y=NULL,tag='a')+T()+theme(axis.text.y=element_text(size=6.2))
sa2 <- ggplot(al,aes(signed_n,plotrow,fill=direction))+geom_col(width=.63)+geom_vline(xintercept=0,size=.25,colour='#9CAEB7')+
 geom_text(aes(label=ifelse(n>0,n,''),hjust=ifelse(signed_n>0,-.3,1.3)),size=2.3)+
 scale_fill_manual(values=c(increase_FDR05=unname(pal['orange']),decrease_FDR05=unname(pal['teal'])),labels=c(decrease_FDR05='Decreased uptake',increase_FDR05='Increased uptake'),name=NULL)+
 scale_x_continuous(limits=c(-75,75),breaks=c(-60,-30,0,30,60),labels=abs)+
 labs(x='Genes with FDR < 0.05',y=NULL)+T()+theme(axis.text.y=element_blank(),axis.ticks.y=element_blank(),legend.position='none')
lev <- c('primary_depleted','primary_rich','secondary_depleted','secondary_rich','HepG2_depleted','HepG2_rich')
tit <- c('HuH7 primary / LP-depleted','HuH7 primary / LP-rich','HuH7 secondary / LP-depleted','HuH7 secondary / LP-rich','HepG2 / LP-depleted','HepG2 / LP-rich')
xr<-range(cross$Hamilton_KO_lfc);yr<-range(cross$Emmer_lfc)
sp <- lapply(seq_along(lev),function(i){ z<-cross[Emmer_contrast==lev[i]]
 ggplot(z,aes(Hamilton_KO_lfc,Emmer_lfc))+
  geom_hline(yintercept=0,colour='#CFD8DC',size=.2)+geom_vline(xintercept=0,colour='#CFD8DC',size=.2)+
  geom_point(data=z[evidence=='Other matched genes'],colour='#ADC5CB',size=.65,alpha=.72)+
  geom_point(data=z[evidence=='Both source FDR < 0.05'],colour=pal['orange'],size=1.1,alpha=.95)+
  scale_x_continuous(limits=xr,breaks=c(-4,-2,0,2))+scale_y_continuous(limits=yr,breaks=c(-4,-2,0,2))+
  labs(x=if(i>3)'Hamilton KO (log2)' else NULL,y=if(i%in%c(1,4))'Emmer KO (log2)' else NULL,title=tit[i],tag=if(i==1)'b' else NULL)+T()+
  theme(axis.text=element_text(size=6),plot.title=element_text(size=6.5,hjust=.5),plot.margin=margin(3,3,3,3))
})
qq <- lapply(c('pLOF','VEST4'),function(assay0){
 z<-ph[assay==assay0]; l<-qlab[assay==assay0]; maxY<-max(z$observed_logP)*1.08
 col<-if(assay0=='pLOF')pal['teal'] else pal['orange']
 qq_points<-function(points)ggplot(points,aes(expected_logP,observed_logP))+
  geom_segment(data=data.table(x0=0,x1=5,y0=0,y1=5),aes(x=x0,xend=x1,y=y0,yend=y1),inherit.aes=FALSE,colour='#A0AEB4',linetype=2,size=.22)+
  geom_point(data=points[significant==FALSE],colour='#BCCCD1',size=.4,alpha=.5)+geom_point(data=points[significant==TRUE],colour=col,size=1.05)
 base<-qq_points(z)
 # Outer plots draw every test. The inset repeats only marks within its explicit
 # 0--5 coordinate window so invisible clipped paths are absent from the PDF.
 zoom<-qq_points(z[between(expected_logP,0,5)&between(observed_logP,0,5)])+
  geom_text_repel(data=l[observed_logP<=5],aes(label=gene),size=2.0,seed=20261105,
   nudge_x=c(1.0,-1.0)[seq_len(nrow(l[observed_logP<=5]))],nudge_y=c(-1.05,.65)[seq_len(nrow(l[observed_logP<=5]))],
   max.overlaps=Inf,min.segment.length=0,segment.size=.18,box.padding=.18,point.padding=.12)+
  coord_cartesian(xlim=c(0,5),ylim=c(0,5),expand=FALSE)+
  scale_x_continuous(breaks=c(0,2,4))+scale_y_continuous(breaks=c(0,2,4))+
  labs(x=NULL,y=NULL)+T()+theme(axis.text=element_text(size=5.3),axis.ticks.length=unit(.6,'mm'),plot.margin=margin(2,2,2,2),panel.border=element_rect(fill=NA,colour='#ABB8BE',size=.22))
 outerlab<-l[observed_logP>5]
 outerlab[,label_dx:=fifelse(gene=='ANGPTL3',-.5,fifelse(gene=='PCSK9'&assay=='VEST4',-.55,0))]
 outerlab[,label_dy:=fifelse(gene=='ANGPTL3',20,fifelse(gene=='PCSK9'&assay=='VEST4',3,0))]
 base+geom_text_repel(data=outerlab,aes(label=gene),nudge_x=outerlab$label_dx,nudge_y=outerlab$label_dy,size=2.2,seed=20261105,max.overlaps=Inf,min.segment.length=0,segment.size=.18,box.padding=.24,point.padding=.15)+
  annotation_custom(ggplotGrob(zoom),xmin=.15,xmax=2.95,ymin=maxY*.3,ymax=maxY*.78)+
  coord_cartesian(xlim=c(0,5),ylim=c(0,maxY),expand=FALSE)+
  scale_x_continuous(breaks=c(0,1,2,3,4,5))+
  labs(x='Expected -log10(P)',y='Observed -log10(Simes P)',title=assay0,tag=if(assay0=='pLOF')'c' else NULL)+T()+theme(plot.title=element_text(size=7,hjust=.5))
})
# Compensation for fixed internal axis slots at the two-column/three-column
# boundaries, verified against final Cairo deviceLoc plot rectangles.
s3<-wrap_plots(c(list(sa1,sa2),sp,qq),design='AAABBB\nCCDDEE\nFFGGHH\nIIIJJJ',heights=c(.94,.72,.72,1.12),widths=c(1,1,.8122,.8122,1,1))

ggplot2::ggsave('Supplementary_Figure_S6.pdf',plot=s3,device=grDevices::cairo_pdf,width=183,height=235,units='mm',family='Times New Roman',bg='white')
