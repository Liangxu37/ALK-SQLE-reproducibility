#!/usr/bin/env Rscript
# Usage: Rscript draw.R 5 .             (or 6). In a packaged source directory: Rscript draw.R 5 .
suppressPackageStartupMessages(library(grid))
args <- commandArgs(TRUE)
figure <- as.integer(args[1])
root <- normalizePath(if (length(args) >= 2) args[2] else ".")
dat <- if (dir.exists(file.path(root,paste0("F",figure)))) file.path(root,paste0("F",figure),"data") else file.path(root,"data")
out <- file.path(root,"art"); dir.create(out,recursive=TRUE,showWarnings=FALSE)
readtab <- function(f) read.csv(file.path(dat,f),check.names=FALSE,stringsAsFactors=FALSE,fileEncoding="UTF-8")
W <- 183; H <- if (figure==5) 181 else 180
family <- "Times New Roman"; ink <- "#173749"; muted <- "#456170"; faint <- "#D7E4E7"
teal <- "#078F9E"; purple <- "#8464B6"; coral <- "#DE7941"; blue <- "#4382B6"
seqpal <- grDevices::colorRampPalette(c("#F0F8F5","#9FE0D5","#46BBBD","#328DB6","#5959A5"))(151)
divpal <- grDevices::colorRampPalette(c("#7359AD","#AB8DC9","#D3C3E1","#F1EFEA","#F7D6AB","#F8AB6F","#D9753F"))(151)
ink_xy <- function(z) unit(z,"mm")
txt <- function(x,y,s,size=8,align="centre",color=ink,bold=FALSE,rot=0){
 grid.text(s,x=ink_xy(x),y=ink_xy(H-y),just=c(align,"center"),rot=rot,gp=gpar(fontfamily=family,fontsize=size,col=color,fontface=if(bold)"bold" else "plain"))
}
line <- function(x1,y1,x2,y2,col=muted,lwd=.6,lty=1) grid.segments(ink_xy(x1),ink_xy(H-y1),ink_xy(x2),ink_xy(H-y2),gp=gpar(col=col,lwd=lwd,lty=lty,lineend="butt"))
points_mm <- function(x,y,col,rad=.42,stroke=NA,lwd=.4){
 grid.circle(ink_xy(x),ink_xy(H-y),r=ink_xy(rad),gp=gpar(fill=col,col=stroke,lwd=lwd))
}
key <- function(x,y,w,pal,lo,hi,zero=FALSE){
 n <- 39; xx <- x+(seq_len(n)-.5)*w/n
 grid.rect(ink_xy(xx),ink_xy(H-y),ink_xy(w/n+.025),ink_xy(1.65),gp=gpar(col=NA,fill=pal[round(seq(1,length(pal),length.out=n))]))
 txt(x-1,y,formatC(lo,digits=1,format="f"),7,"right",muted)
 txt(x+w+1,y,formatC(hi,digits=1,format="f"),7,"left",muted)
 if(zero) line(x+w/2,y-.7,x+w/2,y+.7,"#83929A",.38)
}
letter <- function(x,y,s) txt(x,y,s,12,"left",bold=TRUE)
mapcol <- function(v,l,h,p) p[1+round(pmin(1,pmax(0,(v-l)/(h-l)))*(length(p)-1))]
spatial <- function(x0,y0,w,h,x,y,v,lim,palette,scale_k=NULL,bar=FALSE,rad=.40){
 k <- if(is.null(scale_k)) min((w-2)/diff(range(x)),(h-2)/diff(range(y))) else scale_k
 xx <- x0+w/2+(x-mean(range(x)))*k; yy <- y0+h/2+(y-mean(range(y)))*k
 points_mm(xx,yy,mapcol(v,lim[1],lim[2],palette),rad)
 if(bar) {line(x0+1,y0+h+1,x0+1+1000*k,y0+h+1,ink,.8);txt(x0+1+500*k,y0+h+3.5,"1 mm",7)}
}
axis_box <- function(x,y,w,h,xrange,yrange,xt,yt,xlab,ylab){
 X<- function(v)x+(v-xrange[1])/diff(xrange)*w;Y<-function(v)y+h-(v-yrange[1])/diff(yrange)*h
 line(x,y+h,x+w,y+h);line(x,y,x,y+h)
 for(v in xt){line(X(v),y+h,X(v),y+h+1);txt(X(v),y+h+3.4,as.character(v),7)}
 for(v in yt){line(x-1,Y(v),x,Y(v));txt(x-1.6,Y(v),as.character(v),7,"right")}
 txt(x+w/2,y+h+8.4,xlab,8);txt(x-9.5,y+h/2,ylab,8,rot=90)
 list(X=X,Y=Y)
}
draw5 <- function(){
 cells<-readtab("a_Tian_cells.csv"); limits<-readtab("a_signal_limits.csv"); blocks<-readtab("b_Tian_blocks.csv")
 edges<-readtab("Figure5d_FDR05_named_molecule_network.csv"); named<-readtab("Figure5c_all_named_molecule_associations.csv")
 pca<-readtab("Figure5e_ion_PCA_coordinates.csv"); mm<-match(pca$cell_id,cells$cell_id)
 tests<-readtab("b_all_2512_tests.csv"); sig<-readtab("b_Tian_associations.csv")
 stopifnot(nrow(cells)==1953,!anyDuplicated(cells$cell_id),!anyNA(mm),length(unique(mm))==1953,nrow(blocks)==25,nrow(edges)==40,nrow(named)==490,sum(tests$FDR<.05,na.rm=TRUE)==142)
 letter(2,4,"a");letter(129,4,"b")
 keys<-c("C60: Glul","H2O: PA 40:6","H2O: C22:4")
 for (i in seq_along(keys)){
  col<-keys[i]; l<-limits[match(col,limits$feature),]; x<-5+(i-1)*40
  txt(x+18,7,c("Glul","PA 40:6","C22:4")[i],8.8,bold=TRUE)
  spatial(x,10,36.5,35,cells$x,cells$y,cells[[col]],c(l$lower,l$upper),seqpal,rad=.44)
  key(x+8.5,48,18,seqpal,l$lower,l$upper)
 }
 ax<-axis_box(142,11.5,35,27,c(-25,10),c(-10,10),c(-20,-10,0),c(-8,0,8),"PC1 (29.6%)","PC2 (5.0%)")
 l<-limits[limits$feature==keys[1],];points_mm(ax$X(pca$PC1),ax$Y(pca$PC2),mapcol(cells[[keys[1]]][mm],l$lower,l$upper,seqpal),.29)
 txt(144,50.7,"Glul",7.5,"right");key(152.5,50.7,15,seqpal,l$lower,l$upper)
 letter(2,58,"c");letter(129,58,"d")
 for(i in 1:2){
  x<-15.5+(i-1)*57; v<-keys[i+1]; col<-c(coral,teal)[i]; st<-sig[match(v,sig$ion),]
  txt(x+20,61,paste0("ρ = ",sprintf("%+.3f",st$partial_spearman),"   q = ",sprintf("%.4f",st$FDR)),7.8)
  a<-axis_box(x,65.5,39,27.5,c(-14,14),c(-15,15),c(-10,0,10),c(-10,0,10),"Glul residual rank",paste(sub("H2O: ","",v),"residual rank"))
  xv<-blocks[["C60: Glul residual rank"]];yv<-blocks[[paste(v,"residual rank")]]
  xx<-range(xv); cf<-coef(lm(yv~xv));yy<-cf[1]+cf[2]*xx
  line(a$X(xx[1]),a$Y(yy[1]),a$X(xx[2]),a$Y(yy[2]),col,1.1)
  points_mm(a$X(xv),a$Y(yv),col,.73,"white",.55)
 }
 d<-axis_box(142,65.5,35,27.5,c(-1,1),c(0,2.1),c(-1,0,1),c(0,1,2),"Partial ρ","−log₁₀(q)")
 yv<--log10(named$FDR); stopifnot(all(yv<=2.1,na.rm=TRUE))
 line(142,d$Y(-log10(.05)),177,d$Y(-log10(.05)),"#BA9CA0",.6,3)
 ok<-is.finite(yv)
 points_mm(d$X(named$partial_spearman[ok]),d$Y(yv[ok]),ifelse(named$FDR[ok]<.05,ifelse(named$partial_spearman[ok]>0,coral,teal),"#B9C8CC"),ifelse(named$FDR[ok]<.05,.52,.30))
 letter(2,110,"e")
 for(i in 1:2){
  side<-c("Positive","Negative")[i]; E<-edges[edges$direction==side,]; col<-c(coral,teal)[i]
  left<-if(i==1) 25 else 117;right<-left+38; spr <- unique(E$Protein); spr <- spr[order(tolower(spr), method="radix")]
  mol <- unique(E$Molecule); mol <- mol[order(tolower(mol), method="radix")]
  txt((left+right)/2,113,paste0(side,"  (",nrow(E),")"),8.5,color=col,bold=TRUE)
  y1<-setNames(seq(122,174,length.out=length(spr)),spr);y2<-setNames(seq(119,176,length.out=length(mol)),mol)
  for(j in seq_len(nrow(E))){
   ay<-y1[E$Protein[j]]; by<-y2[E$Molecule[j]]
   grid.bezier(ink_xy(c(left,left+15,right-15,right)),ink_xy(H-c(ay,ay,by,by)),gp=gpar(col=grDevices::adjustcolor(col,alpha.f=.56),fill=NA,lwd=.42+1.3*abs(E$partial_spearman[j])))
  }
  points_mm(rep(left,length(spr)),y1,col,.66);points_mm(rep(right,length(mol)),y2,col,.66)
  for(s in spr)txt(left-1.7,y1[s],s,7.35,"right")
  for(s in mol)txt(right+1.7,y2[s],s,7.35,"left")
 }
}
draw6 <- function(){
 z<-readtab("S20a_zonation_all_spots.csv"); zlim<-readtab("S20ab_color_limits.csv"); spots<-readtab("c_Guilliams_H37_spots.csv")
 l<-readtab("c_score_limits.csv"); manifest<-readtab("d_section_manifest.csv"); all<-readtab("S20c_all_pathway_context_associations.csv"); donor<-readtab("d_Guilliams_donors.csv")
 stopifnot(nrow(z)==6804,nrow(spots)==1180,nrow(all)==117,nrow(donor)==8,all(table(z$gsm)==manifest$spots),setequal(unique(z$donor),donor$donor))
 letter(2,4,"a")
 zz<-split(z,z$gsm)
 scale <- min(vapply(zz,function(v) min(31/diff(range(v$x_um)),32/diff(range(v$y_um))),numeric(1)))
 for(i in seq_along(zz)){
  a<-zz[[i]]; x<-4+(i-1)*35.2; legendx<-x+16.5; L<-zlim[zlim$program=="zonation",]
  txt(legendx,6.7,c("H35 · 1","H35 · 2","H36","H37","H38")[i],8.5,bold=TRUE)
  txt(legendx,10.5,unique(a$condition),7.4,color=muted)
  spatial(x,13,33,32,a$x_um,a$y_um,a$zonation,c(L$lower,L$upper),divpal,scale,bar=i==1,rad=.38)
 }
 txt(105,49.4,"Pericentral − periportal score",7.7,"right");key(114,49.4,29,divpal,L$lower,L$upper,TRUE)
 letter(2,57,"b")
 ks<-c("marker_LAM","R-HSA-9029569","R-HSA-8964043")
 for(i in 1:3){
  k<-ks[i]; ll<-l[l$program==k,]; x<-7+(i-1)*59.0
  txt(x+25,60,c("LAM markers","LXR-regulated cholesterol efflux","Plasma lipoprotein clearance")[i],8.6,bold=TRUE)
  spatial(x+2,63,46,41,spots$x_um,spots$y_um,spots[[k]],c(ll$lower,ll$upper),divpal,bar=i==1,rad=.62)
  key(x+15,110,20,divpal,ll$lower,ll$upper,TRUE)
 }
 letter(2,119,"c");letter(101,119,"d")
 # Distribute exact observed coefficients in fixed-width bins solely to separate overlapping points.
 X<-function(v)29+(v+.6)/1.2*64
 for(j in 1:3){
  cxt<-c("Zonation","Kupffer","LAM")[j]; r<-all[all$context==cxt,]; y<-128+(j-1)*12.2
  line(X(-.60),y,X(.60),y,"#D6E0E1",.50);txt(25.5,y,cxt,7.7,"right")
  vv<-r$median_partial_spearman; group<-round(vv/.039);o<-order(group,vv)
  offset<-numeric(length(vv));for(b in unique(group)){ii<-o[group[o]==b];offset[ii]<-(seq_along(ii)-(length(ii)+1)/2)*1.23}
  cons<-r$positive_donors==4|r$negative_donors==4
  points_mm(X(vv),y+offset,ifelse(cons,ifelse(vv>=0,coral,teal),"#C9D5D7"),.67,"white",.3)
 }
 line(X(0),123,X(0),158,"#7C9297",.60,3);line(X(-.6),159,X(.6),159)
 for(v in c(-.6,-.3,0,.3,.6)){line(X(v),159,X(v),160);txt(X(v),162.4,format(v,trim=TRUE),7)}
 txt(61,168,"Median partial ρ across four donors",8)
 points_mm(c(21,52,77),174,c(teal,coral,"#C9D5D7"),.75)
 txt(23,174,"4/4 negative",7.2,"left");txt(54,174,"4/4 positive",7.2,"left");txt(79,174,"Mixed",7.2,"left")
 XX<-function(v)123+v/.60*52; ys<-seq(128,151,length.out=4); ids<-sort(unique(donor$donor))
 for(j in 1:4){
  dr<-donor[donor$donor==ids[j],];a<-dr$partial_spearman[dr$reactome==ks[2]];b<-dr$partial_spearman[dr$reactome==ks[3]]
  txt(119,ys[j],ids[j],7.8,"right")
  line(XX(a),ys[j]-.62,XX(b),ys[j]+.62,"#A6B4BE",.95);points_mm(XX(a),ys[j]-.62,purple,.92,"white",.45);points_mm(XX(b),ys[j]+.62,teal,.92,"white",.45)
 }
 line(XX(0),124,XX(0),156,"#9CB0B2",.55,3);line(XX(0),159,XX(.6),159)
 for(v in c(0,.2,.4,.6)){line(XX(v),159,XX(v),160);txt(XX(v),162.4,format(v,trim=TRUE),7)}
 txt(149,168,"LAM–program partial ρ",8)
 points_mm(c(116,145),174,c(purple,teal),.78)
 txt(118,174,"LXR efflux",7.2,"left");txt(147,174,"Lipoprotein clearance",7.2,"left")
}
for(ext in c("pdf","svg","png")){
 f<-file.path(out,paste0("Figure_",figure,".",ext))
 if(ext=="pdf")cairo_pdf(f,width=W/25.4,height=H/25.4,family=family,onefile=TRUE)
 if(ext=="svg")svglite::svglite(f,width=W/25.4,height=H/25.4,bg="white",fix_text_size=FALSE)
 if(ext=="png")ragg::agg_png(f,width=W,height=H,units="mm",res=360,background="white")
 grid.newpage();if(figure==5)draw5() else draw6();dev.off()
}
