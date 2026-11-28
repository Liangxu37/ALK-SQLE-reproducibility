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

ea<-read.csv('S5/panels_abc_all_unassigned_ion_associations.csv');mzkey<-read.csv('S5/panels_abc_mz_index_key.csv')
ea$protein_label<-factor(ea$protein_label,levels=rev(unique(ea$protein_label)))
groups<-split(seq_len(nrow(mzkey)),ceiling(seq_len(nrow(mzkey))/41))
pages5a<-lapply(seq_along(groups),function(i){ids<-groups[[i]];z<-filter(ea,ion_index%in%ids);z$mass<-factor(mzkey$source_label[match(z$ion_index,mzkey$ion_index)],levels=mzkey$source_label[ids]);p<-ggplot(z,aes(mass,protein_label,fill=partial_spearman))+geom_tile(colour='white',size=.12)+geom_point(data=filter(z,FDR<.05),shape=21,size=1.1,stroke=.22,fill='white')+divfill(1,'Partial r')+labs(x='Unassigned m/z',y=NULL)+heat_theme+theme(axis.text.x=element_text(size=7,angle=65,hjust=1),axis.text.y=element_text(size=7.8));tag(p,letters[i])})
save_page('Supplementary_Figure_S9',lapply(1:3,function(i)placement(pages5a[[i]],paste0('S5a',i),3,3+(i-1)*88,204,84)),210,270,'Every one of the 1708 associations retained; all 122 m/z labels shown in ascending original index, 41/41/40 channels; fixed [-1,1] scale.')
