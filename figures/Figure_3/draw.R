#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(grid))
args<-commandArgs(TRUE);root<-normalizePath(if(length(args))args[1] else '.')
setwd(root);dir.create('art',showWarnings=FALSE);dir.create('qa',showWarnings=FALSE)
dat<-read.csv('data/biological_targets_matched.csv',stringsAsFactors=FALSE)
dat$sterol_member<-tolower(as.character(dat$sterol_member))=='true'
guide<-read.csv('data/SQLE_matched_guides.csv',stringsAsFactors=FALSE)
stopifnot(nrow(dat)==1504,nrow(guide)==30,length(unique(dat$target))==752,sum(dat$sterol_member)==10)
W<-183;H<-181;family<-'Times New Roman'
ink<-'#203C48';muted<-'#47636F';neutral<-'#C3D5DC';teal<-'#149EAA';purple<-'#9471C9';orange<-'#F4A340';blue<-'#548AC3';light<-'#E8EFF1'
mm<-function(z)unit(z,'mm')
txt<-function(x,y,s,size=8,align='centre',col=ink,bold=FALSE,rot=0){grid.text(s,x=mm(x),y=mm(H-y),just=c(align,'center'),rot=rot,gp=gpar(fontfamily=family,fontsize=size,col=col,fontface=if(bold)'bold' else 'plain'))}
line<-function(x,y,X,Y,col=muted,lwd=.55,lty=1)grid.segments(mm(x),mm(H-y),mm(X),mm(H-Y),gp=gpar(col=col,lwd=lwd,lty=lty))
dots<-function(x,y,col,r=.55,stroke=NA,lwd=.45){grid.circle(mm(x),mm(H-y),r=mm(r),gp=gpar(col=stroke,fill=col,lwd=lwd))}
letter<-function(x,y,s)txt(x,y,s,11,'left',bold=TRUE)
layouts<-list()
axis<-function(id,x,y,w,h,xr,yr,xt,yt,xlab,ylab,ytlabels=yt){
 X<-function(v)x+(v-xr[1])/diff(xr)*w;Y<-function(v)y+h-(v-yr[1])/diff(yr)*h
 line(x,y+h,x+w,y+h);line(x,y,x,y+h)
 for(t in xt){line(X(t),y+h,X(t),y+h+.9);txt(X(t),y+h+3,as.character(t),7.3)}
 for(j in seq_along(yt)){t<-yt[j];line(x-.9,Y(t),x,Y(t));txt(x-1.4,Y(t),as.character(ytlabels[j]),7.3,'right')}
 txt(x+w/2,y+h+7.3,xlab,8.1);txt(x-9.4,y+h/2,ylab,8.1,rot=90)
 pushViewport(viewport(x=mm(x),y=mm(H-y-h),width=mm(w),height=mm(h),just=c('left','bottom')))
 lo<-deviceLoc(unit(0,'npc'),unit(0,'npc'),valueOnly=TRUE);hi<-deviceLoc(unit(1,'npc'),unit(1,'npc'),valueOnly=TRUE)
 layouts[[id]]<<-list(id=id,bbox_pt=c(lo$x,lo$y,hi$x,hi$y)*72)
 popViewport()
 list(X=X,Y=Y)
}
scatter<-function(id,x,medium){
 a<-axis(id,x,13,68,60,c(-4.5,3.3),c(-3.3,2.5),c(-4,-2,0,2),c(-3,-2,-1,0,1,2),'WT sorting enrichment (log2)','LDLR-KO sorting enrichment (log2)')
 line(a$X(0),13,a$X(0),73,light,.55);line(x,a$Y(0),x+68,a$Y(0),light,.55)
 xx<-c(-3.3,2.5);line(a$X(xx[1]),a$Y(xx[1]),a$X(xx[2]),a$Y(xx[2]),'#B4C6CE',.6,3)
 z<-dat[dat$medium==medium,];stopifnot(nrow(z)==752)
 stopifnot(all(z$lfc_WT>= -4.5 & z$lfc_WT<=3.3),all(z$lfc_LDLR_KO>= -3.3 & z$lfc_LDLR_KO<=2.5))
 dots(a$X(z$lfc_WT),a$Y(z$lfc_LDLR_KO),neutral,.39)
 zz<-z[z$sterol_member,];dots(a$X(zz$lfc_WT),a$Y(zz$lfc_LDLR_KO),teal,.8,'white',.7)
 sq<-z[z$target=='SQLE',];dots(a$X(sq$lfc_WT),a$Y(sq$lfc_LDLR_KO),orange,1.06,ink,.5)
 ld<-z[z$target=='LDLR',];dots(a$X(ld$lfc_WT),a$Y(ld$lfc_LDLR_KO),purple,.82,'white',.7)
 lab<-if(medium=='Lipoprotein-depleted')data.frame(target=c('SQLE','LSS','SREBF1','SREBF2','EBP','LDLR'),x=c(2.48,1.23,-2.80,1.65,1.7,-3.65),y=c(.97,2.10,.75,-.26,-1.03,.42)) else data.frame(target=c('SQLE','LSS','SREBF1','SREBF2','EBP','LDLR'),x=c(2.60,-.80,-2.65,1.63,2.10,-3.58),y=c(1.80,1.82,-.65,-1.35,.30,.91))
 for(i in seq_len(nrow(lab))){
  r<-lab[i,];v<-z[z$target==r$target,];cc<-if(r$target=='SQLE')'#C87815' else if(r$target=='LDLR')purple else '#087E89'
  tx<-a$X(r$x);ty<-a$Y(r$y);px<-a$X(v$lfc_WT);py<-a$Y(v$lfc_LDLR_KO)
  tg<-textGrob(r$target,gp=gpar(fontfamily=family,fontsize=7.4,fontface=if(r$target=='SQLE')'bold' else 'plain'))
  hw<-convertWidth(grobWidth(tg),'mm',valueOnly=TRUE)/2+.65;hh<-1.8
  dx<-px-tx;dy<-py-ty;mult<-min(hw/max(abs(dx),1e-8),hh/max(abs(dy),1e-8))
  line(px,py,tx+mult*dx,ty+mult*dy,cc,.45)
  txt(a$X(r$x),a$Y(r$y),r$target,7.4,col=cc,bold=r$target=='SQLE')
 }
 txt(x+34,6,medium,8.6,bold=FALSE)
}
guides<-function(id,x,medium){
 a<-axis(id,x,108,68,59,c(-1,5.2),c(.3,15.7),c(-1,0,1,2,3,4,5),1:15,'Sorting enrichment (log2)','SQLE guide',15:1)
 z<-guide[guide$medium==medium,];stopifnot(nrow(z)==15)
 line(a$X(0),108,a$X(0),167,'#ACBCC4',.7,3)
 for(i in seq_len(nrow(z))){r<-z[i,];Y<-a$Y(16-r$guide_number);line(a$X(r$lfc_WT),Y,a$X(r$lfc_LDLR_KO),Y,'#AFC5CF',1.15);dots(a$X(r$lfc_WT),Y,teal,.80,'white',.55);dots(a$X(r$lfc_LDLR_KO),Y,purple,.80,'white',.55)}
 txt(x+34,101,medium,8.6)
}
draw<-function(){
 grid.newpage();grid.rect(gp=gpar(fill='white',col=NA));layouts<<-list()
 letter(2,5,'a');scatter('a',17,'Lipoprotein-depleted');letter(94,5,'b');scatter('b',109,'Lipoprotein-rich')
 dots(27,89,neutral,.55);txt(29,89,'Other targets',7.6,'left');dots(65,89,teal,.7);txt(67,89,'Sterol pathway',7.6,'left');dots(110,89,orange,.85,ink,.4);txt(112,89,'SQLE',7.6,'left');dots(142,89,purple,.7);txt(144,89,'LDLR',7.6,'left')
 letter(2,100,'c');guides('c',17,'Lipoprotein-depleted');letter(94,100,'d');guides('d',109,'Lipoprotein-rich')
 dots(64,178,teal,.75);txt(66,178,'WT',7.6,'left');dots(98,178,purple,.75);txt(100,178,'LDLR KO',7.6,'left')
}
svglite::svglite('art/Figure_5.svg',width=W/25.4,height=H/25.4);draw();dev.off()
grDevices::cairo_pdf('art/Figure_5.pdf',width=W/25.4,height=H/25.4,family=family);draw()
jsonlite::write_json(list(schema_version=1L,backend='r-grid',figure=list(width_pt=W/25.4*72,height_pt=H/25.4*72),panels=unname(layouts),row_groups=list(c('a','b'),c('c','d')),column_groups=list(c('a','c'),c('b','d')),exemptions=list()),'qa/Figure_5.alignment-layout.json',auto_unbox=TRUE,pretty=TRUE,digits=NA)
dev.off()
ragg::agg_png('art/Figure_5.png',width=W,height=H,units='mm',res=330);draw();dev.off()
cat('Figure 5 exported from 1,504 matched biological-target rows and 30 paired guide rows.\n')

