library(ggplot2);library(dplyr);library(tidyr);library(grid)
font<-'Times New Roman'
cc <- c(teal='#22A9B5',orange='#F5A64B',purple='#9878CF',ink='#26333B',zero='#FAFAF8',na='#B7BDC4')
clcol <- setNames(c('#22A9B5','#F5A64B','#9878CF','#64C9B1','#EC8D9C','#6BAFD6','#C8B768','#B6A0DD'),0:7)
doncol <- c(H35='#22A9B5',H36='#F5A64B',H37='#9878CF',H38='#70BAD6')
theme_set(theme_classic(base_size=8,base_family='Times New Roman')+theme(
 axis.text=element_text(size=7,colour=cc['ink']),axis.title=element_text(size=8),
 axis.line=element_line(size=.25,colour=cc['ink']),axis.ticks=element_line(size=.22),
 panel.grid=element_blank(),strip.background=element_blank(),strip.text=element_text(size=8,face='bold'),
 plot.title=element_blank(),plot.subtitle=element_blank(),plot.caption=element_blank(),
 legend.title=element_text(size=7.5),legend.text=element_text(size=7),legend.key.size=unit(3,'mm'),
 plot.margin=margin(2,2,2,2),plot.background=element_rect(fill='white',colour=NA)))
tag <- function(p,letter) p+labs(tag=letter)+theme(plot.tag=element_text(size=11,face='bold',family=font),plot.tag.position=c(0,1))
divfill <- function(lim,title,position='bottom')scale_fill_gradient2(low=cc['teal'],mid=cc['zero'],high=cc['orange'],midpoint=0,limits=c(-lim,lim),oob=scales::squish,na.value=cc['na'],name=title,guide=guide_colourbar(raster=FALSE,title.position='top',barwidth=unit(if(position=='bottom')32 else 3,'mm'),barheight=unit(if(position=='bottom')2.5 else 24,'mm')))
seqcolor <- function(title='Within-channel signal')scale_colour_gradientn(colours=c('#EFF4F4','#87D1D4','#22A9B5','#6C459C'),values=c(0,.38,.7,1),limits=c(0,1),oob=scales::squish,na.value=cc['na'],breaks=c(0,1),labels=c('P2','P98'),name=title,guide=guide_colourbar(raster=FALSE,title.position='top',barwidth=unit(36,'mm'),barheight=unit(2.5,'mm')))
heat_theme <- theme(axis.line=element_blank(),axis.ticks=element_blank(),legend.position='bottom',axis.text.y=element_text(size=7),axis.text.x=element_text(size=7),plot.margin=margin(3,3,3,3))
void_theme <- theme_void(base_family=font,base_size=8)+theme(plot.title=element_blank(),strip.text=element_text(size=8,face='bold'),legend.position='bottom',legend.text=element_text(size=7),legend.title=element_text(size=7.5),plot.margin=margin(3,3,3,3),panel.spacing=unit(2,'mm'))

# Assemble at fixed millimetre positions; measure the actual rendered grid
# panel viewports on the same final Cairo device. Units are never estimated.
placement <- function(p,id,x,y,w,h)list(plot=p,id=id,x=x,y=y,w=w,h=h)
draw_page <- function(items,width,height,measure=FALSE) {
 grid.newpage();rects<-list()
 gtables<-lapply(items,function(it)ggplotGrob(it$plot))
 if(all(vapply(items,function(it)grepl('^S5a',it$id),logical(1)))){
  shared_w<-do.call(unit.pmax,lapply(gtables,function(g)g$widths));shared_h<-do.call(unit.pmax,lapply(gtables,function(g)g$heights))
  gtables<-lapply(gtables,function(g){g$widths<-shared_w;g$heights<-shared_h;g})
 }
 for(ii in seq_along(items)){it<-items[[ii]]
  pushViewport(viewport(x=unit(it$x,'mm'),y=unit(height-it$y,'mm'),width=unit(it$w,'mm'),height=unit(it$h,'mm'),just=c('left','top'),name=it$id))
  grid.draw(gtables[[ii]]);grid.force();upViewport(0)
  if(measure)rects[[it$id]]<-capture_panels(it$id)
 }
 if(measure)bind_rows(rects)else invisible(NULL)
}

save_page<-function(stem,items,width,height,...) {
  cairo_pdf(paste0(stem,'.pdf'),width=width/25.4,height=height/25.4,family='Times New Roman',bg='white')
  draw_page(items,width,height,FALSE)
  dev.off()
}

readsrc<-function(n,group) read.csv(file.path('S4',paste0(n,'.csv')))
qc<-readsrc('donor_section_manifest','S4');sectionids<-qc$gsm
sectionlabels<-c('H35 · 1','H35 · 2','H36','H37','H38')
circles <- function(d,key){n<-nrow(d);a<-seq(0,2*pi,length.out=17)[-17]
 data.frame(section=rep(d$section,each=16),id=rep(seq_len(n),each=16),x=rep(d$x_um,each=16)+rep(27.5*cos(a),n),y=rep(d$y_um,each=16)+rep(27.5*sin(a),n),score=rep(d[[key]],each=16))}
space_plot <- function(d,key,lim,facets=FALSE,legend_title=NULL){
 rng<-c(-100,max(c(d$x_um,d$y_um))+100)
 bars<-unique(d['section']);bars$x<-100;bars$xend<-1100;bars$y<-rng[2]+80
 p<-ggplot(circles(d,key),aes(x,y,group=id,fill=score))+geom_polygon(colour=NA)+
  geom_segment(data=bars,aes(x=x,xend=xend,y=y,yend=y),inherit.aes=FALSE,size=.4,colour=cc['ink'])+
  geom_text(data=bars,aes(x=600,y=y+250,label='1 mm'),inherit.aes=FALSE,size=2.47)+
  divfill(lim,if(!is.null(legend_title))legend_title else if(key=='zonation')'Zonation score'else'Program score')+
  coord_fixed(xlim=rng,ylim=c(rng[2]+500,rng[1]),expand=FALSE)+void_theme
 if(facets)p<-p+facet_wrap(~section,nrow=1)
 p
}

path_labels <- unique(readsrc('pathway_label_key','S4')$path_label)
pathlevels <- rev(path_labels[order(tolower(path_labels), method='radix')])
vs<-readsrc('panel_a_all_sections_marker_programs','S4');ls<-readsrc('panel_a_color_limits','S4');mi<-readsrc('panel_b_lipid_program_spatial_autocorrelation','S4');ca<-readsrc('panel_c_LAM_lipid_associations_by_section','S4');all4<-readsrc('complete_section_pathway_context_tests','S4');lab4<-readsrc('pathway_label_key','S4')
vs$section<-factor(vs$gsm,levels=sectionids,labels=sectionlabels)
map4s<-lapply(1:2,function(i){p<-space_plot(vs,ls$program[i],ls$upper[i],TRUE,legend_title=c('Kupffer score','LAM score')[i]);if(i==1)tag(p,'a')else p})
for(nm in c('mi','ca')){z<-get(nm);z$label<-factor(z$path_label,levels=pathlevels);z$section<-factor(z$gsm,levels=sectionids,labels=sectionlabels);assign(nm,z)}
ps4b<-tag(ggplot(mi,aes(section,label,fill=moran_I))+geom_tile(colour='white',size=.2)+scale_fill_gradientn(colours=c('#F2F6F5','#8FD3D5','#22A9B5','#9878CF'),limits=range(mi$moran_I),na.value=cc['na'],name="Moran's I",guide=guide_colourbar(raster=FALSE,barwidth=unit(32,'mm'),barheight=unit(2.5,'mm'),title.position='top'))+labs(x=NULL,y=NULL)+heat_theme,'b')
ps4c<-tag(ggplot(ca,aes(section,label,fill=partial_spearman))+geom_tile(colour='white',size=.2)+geom_point(data=filter(ca,FDR_all_section_tests<.05),shape=21,size=1.3,stroke=.25,fill='white')+divfill(ceiling(max(abs(ca$partial_spearman))*10)/10,'Partial r')+labs(x=NULL,y=NULL)+heat_theme,'c')
save_page('Supplementary_Figure_S10',list(placement(map4s[[1]],'S4a1',3,3,204,54),placement(map4s[[2]],'S4a2',3,60,204,54),placement(ps4b,'S4b',3,120,101,139),placement(ps4c,'S4c',107,120,100,139)),210,265,'All 6804 spots, two marker programs and all 195 entries in each matrix; common alphabetical pathway order across Figure4c and S4b/c.')

