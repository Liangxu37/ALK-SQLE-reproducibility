library(data.table)
suppressPackageStartupMessages({library(ggplot2);library(patchwork);library(grid);library(jsonlite);library(svglite);library(ragg)})
pal<-c(teal='#22A9B5',orange='#F5A64B',purple='#9878CF',ink='#26333B',gray='#BBC7CC',missing='#DCE3E7')
pdfFonts(`Times New Roman`=pdfFonts('Times')[[1]])
update_geom_defaults('text',list(family='Times New Roman'))
update_geom_defaults('label',list(family='Times New Roman'))
theme_bright<-function(size=7.5) theme_classic(base_family='Times New Roman',base_size=size)+theme(
 axis.text=element_text(size=size-.5,colour=pal['ink']),axis.title=element_text(size=size,colour=pal['ink']),
 axis.line=element_line(size=.25,colour=pal['ink']),axis.ticks=element_line(size=.23,colour=pal['ink']),
 plot.title=element_blank(),plot.subtitle=element_blank(),plot.caption=element_blank(),
 plot.tag=element_text(size=10,face='bold',family='Times New Roman'),
 strip.background=element_blank(),strip.text=element_text(size=size-.2,face='bold'),
 legend.title=element_text(size=size-.5),legend.text=element_text(size=size-1),
 legend.key.height=unit(3,'mm'),legend.key.width=unit(4,'mm'),
 panel.grid=element_blank(),plot.margin=margin(5,6,4,5))
theme_set(theme_bright())
bright_div<-function(limits,name,barheight=27,barwidth=3,breaks=waiver()) {
 scale_fill_gradientn(colours=c('#22A9B5','#8DD6D7','#FBFAF5','#F8CF88','#F5A64B'),
  values=c(0,.25,.5,.75,1),limits=limits,na.value=pal['missing'],name=name,breaks=breaks,
  guide=guide_colourbar(raster=FALSE,barheight=unit(barheight,'mm'),barwidth=unit(barwidth,'mm')))
}
# Re-style precomputed ggplot objects. Original data, scale transforms/ranges,
# geoms, source intervals, clustering and source statistics remain intact.
restyle_frozen<-function(p) {
 if(inherits(p,'patchwork')) p$patches$plots<-lapply(p$patches$plots,restyle_frozen)
 if(inherits(p,'ggplot')) {
  p$labels$title<-NULL;p$labels$subtitle<-NULL;p$labels$caption<-NULL
  blank_axis_text<-inherits(p$theme$axis.text,'element_blank')
  blank_axis_title<-inherits(p$theme$axis.title,'element_blank')
  p$theme<-p$theme+theme(plot.title=element_blank(),plot.subtitle=element_blank(),plot.caption=element_blank(),
    text=element_text(family='Times New Roman',colour=pal['ink']),
    legend.title=element_text(size=7),legend.text=element_text(size=6.5),
    plot.tag=element_text(size=10,face='bold',family='Times New Roman'),strip.text=element_text(size=7,face='bold'))
  if(!blank_axis_text)p$theme<-p$theme+theme(axis.text=element_text(size=7,colour=pal['ink']))
  if(!blank_axis_title)p$theme<-p$theme+theme(axis.title=element_text(size=7.5))
  for(i in seq_along(p$layers)) {
   if(inherits(p$layers[[i]]$geom,'GeomText')||inherits(p$layers[[i]]$geom,'GeomTextRepel')) {
    p$layers[[i]]$aes_params$family<-'Times New Roman'
    if(!is.null(p$layers[[i]]$aes_params$size))p$layers[[i]]$aes_params$size<-max(p$layers[[i]]$aes_params$size,2.25)
   }
  }
  if(length(p$scales$scales)) for(i in seq_along(p$scales$scales)) {
   sc<-p$scales$scales[[i]]
   if(inherits(sc,'ScaleContinuous')&&'fill'%in%sc$aesthetics&&!is.null(sc$palette)&&!is.null(sc$name)) {
    label<-paste(sc$name,collapse='')
    if(grepl('response|Signed|log2|Program|Effect|effect|rho|correlation|Difference|delta|Mean L1000',label)) {
     sc$palette<-scales::gradient_n_pal(c('#22A9B5','#8DD6D7','#FBFAF5','#F8CF88','#F5A64B'),values=c(0,.25,.5,.75,1),space='Lab')
     sc$na.value<-pal['missing'];p$scales$scales[[i]]<-sc
    }
   }
  }
 }
 p
}

O<-'S16'
contexts<-c('Mouse liver\nCrizotinib','H2228\nAlectinib','H2228\nLorlatinib','A925L\nAlectinib','A925L\nLorlatinib')
cap<-fread('../S4/tables/sterol_GPR_effects_unique.tsv');cap[,condition:=paste(cell_line,drug,ifelse(duration_h==216,'9 d',paste(duration_h,'h')),sep=' · ')]
orders<-unique(cap[order(state=='mouse',state=='dt',cell_line,drug,duration_h),condition]);orders<-c(setdiff(orders,grep('ICR liver',orders,value=TRUE)),grep('ICR liver',orders,value=TRUE))
rp<-fread(cmd=paste('gzip -dc',shQuote(file.path(O,'reporter_metabolites_all_primary.tsv.gz'))));md<-fread(file.path(O,'primary_comparisons.tsv'))
rp<-merge(rp,md[,.(model,state,drug,cell_line)],by='model')
rpall<-copy(rp);rp<-rp[state%in%c('mouse','dt')];rp[,context:=ifelse(state=='mouse',contexts[1],paste(cell_line,drug,sep='\n'))];rp[,context:=factor(context,levels=contexts)]
rp[,sterol:=grepl('Cholesterol biosynthesis',subsystems,fixed=TRUE)]
pe<-ggplot(rp,aes(mean_logFC,reporter_z))+geom_point(aes(size=n_measured_genes),colour='#C8D5DC',alpha=.42)+
  geom_point(data=rp[sterol==TRUE],aes(fill=mean_logFC),shape=21,colour='#687A83',size=2.0,stroke=.2)+
  facet_wrap(~context,ncol=3)+scale_size_continuous(range=c(.4,3.4),breaks=c(3,20,100),name='Neighbor genes')+
  scale_fill_gradientn(colours=c(pal['teal'],'#FBFAF5',pal['orange']),limits=c(-3,3),oob=scales::squish,name='Sterol-neighbor\nmean log2FC',guide=guide_colourbar(raster=FALSE))+
  labs(x='Mean neighboring-enzyme log2FC',y='Reporter score (background standardized)',tag='a')+theme_bright(8)+theme(legend.position='bottom')
mc<-rpall[,.(low=quantile(reporter_z,.05),median=median(reporter_z),high=quantile(reporter_z,.95),maximum=max(reporter_z),n_neighborhoods=.N),by=model]
mc<-merge(mc,md[,.(model,cell_line,drug,duration_h,state)],by='model')
mc[,condition:=paste(cell_line,drug,ifelse(duration_h==216,'9 d',paste(duration_h,'h')),sep=' · ')]
mc[,condition:=factor(condition,levels=rev(orders))]
fwrite(mc,file.path(O,'reporter_plot_distribution_summary.tsv'),sep='\t')
pf<-ggplot(mc,aes(y=condition,colour=drug))+geom_vline(xintercept=0,linetype=2,colour='#BBC7CC',size=.3)+
  geom_segment(aes(x=low,xend=high,yend=condition),size=1.2,alpha=.6)+geom_point(aes(x=median),size=1.8)+
  geom_point(aes(x=maximum),shape=21,fill='white',size=1.8,stroke=.6)+
  scale_colour_manual(values=c(Crizotinib=unname(pal['orange']),Alectinib=unname(pal['teal']),Lorlatinib=unname(pal['purple']),Brigatinib='#71B8D4'))+
  labs(x='Reporter score',y=NULL,tag='b')+theme_bright(7)+theme(legend.position='none',axis.text.y=element_text(size=6.8))
sup<-pe/pf+plot_layout(heights=c(1.1,1))

ggplot2::ggsave('Supplementary_Figure_S5.pdf',plot=sup,device=grDevices::cairo_pdf,width=210,height=290,units='mm',family='Times New Roman',bg='white')
