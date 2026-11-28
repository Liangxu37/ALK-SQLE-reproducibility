# Rebuild from the unzipped source package using Rscript figure4.R.
suppressPackageStartupMessages({library(grid);library(svglite)})
argv <- commandArgs(FALSE)
base <- dirname(normalizePath(sub("^--file=","",grep("^--file=",argv,value=TRUE)[1])))
read <- function(name) read.csv(file.path(base,name),stringsAsFactors=FALSE,check.names=FALSE)
genes <- read("data/eligible_genes.csv"); pairs <- read("data/paired_487_gene_effects.csv")
ranks <- subset(genes,biological_rank<=27); ranks <- ranks[order(ranks$biological_rank),]
ev <- read("old/tables/Review_C_top27_evidence.csv")
hep <- read("old/tables/Review_C_SQLE_host_all_conditions.csv")
tum <- read("old/tables/Review_C_SQLE_tumour_all_contrasts.csv")
flag <- function(x) x %in% c(TRUE,"True","TRUE")
stopifnot(nrow(genes)==23633,nrow(pairs)==487,nrow(ranks)==27,nrow(ev)==135,nrow(hep)==15,nrow(tum)==26)
programme <- flag(genes$recurrent_lipid_program_member)
replicate_ko <- flag(genes$independent_primary_recurrence)
stopifnot(identical(genes$gene_key[programme & replicate_ko],"SQLE"))
W <- 183; H <- 204
ink <- "#172E37"; mute <- "#43606C"; soft <- "#9AAEB3"; gridc <- "#DCE8E8"
teal <- "#159C9B"; violet <- "#8361BB"; amber <- "#E88329"; blue <- "#507FBF"
drugcol <- c(Crizotinib="#138F98",Alectinib="#8E68BF",Brigatinib="#3185B2",Lorlatinib="#E48C38")
u <- function(x)unit(x,"mm"); v <- function(y)unit(H-y,"mm")
Tt <- function(x,y,s,sz=7,adj="centre",col=ink,b=FALSE,rot=0)
  grid.text(s,u(x),v(y),just=c(adj,"centre"),rot=rot,gp=gpar(fontfamily="Times New Roman",fontsize=sz,fontface=if(b)"bold" else "plain",col=col,lineheight=.96))
L <- function(x,y,X,Y,col=soft,wd=.65,lt=1)grid.segments(u(x),v(y),u(X),v(Y),gp=gpar(col=col,lwd=wd,lty=lt,lineend="butt"))
Rr <- function(x,y,w,h,fill)grid.rect(u(x),v(y),u(w),u(h),just=c("left","top"),gp=gpar(fill=fill,col=NA))
poly <- function(x,y,fill)grid.polygon(u(x),v(y),gp=gpar(fill=fill,col=NA))
P <- function(x,y,r=0.8,col=teal,fill=col,pch=21,wd=.65)grid.points(u(x),v(y),pch=pch,size=u(r*2.5),gp=gpar(col=col,fill=fill,lwd=wd))
tag <- function(x,y,s)Tt(x,y,s,11,"left",ink,TRUE)
rng <- function(z,lo,hi,a,b) a+(z-lo)*(b-a)/(hi-lo)
curve_band <- function(x,X,start,end,height,color){
 t<-seq(0,1,length.out=60); yy<-start+(end-start)*(3*t^2-2*t^3); xx<-x+(X-x)*t
 poly(c(xx,rev(xx)),c(yy,rev(yy+height)),color)
}
draw <- function(){
 grid.newpage()
 tag(1.2,3.6,"a");tag(77,3.6,"b")
 # Width of each band represents number of genes in this exact union.
 Tt(5,11.3,"Gene set",7.5,"left",ink,TRUE);Tt(47.8,11.3,"Primary KO support",7.5,"left",ink,TRUE)
 n0 <- sum(programme & genes$n_primary_papers_significant==0,na.rm=TRUE)
 n1 <- sum(programme & genes$n_primary_papers_significant==1,na.rm=TRUE)
 n2 <- sum(programme & replicate_ko); n3 <- sum(!programme & replicate_ko)
 k <- .89; yy <- c(18,41.6,52.0)
 curve_band(20,47,18,yy[1],k*n0,"#D3C9EB")
 curve_band(20,47,18+k*n0,yy[2],k*n1,"#A38ACD")
 curve_band(20,47,18+k*(n0+n1),yy[3],k*n2,amber)
 curve_band(20,47,52+k,yy[3]+k,n3*k,"#83CCC6")
 Rr(18.8,18,1.2,27*k,violet);Rr(18.8,52+k,1.2,n3*k,teal)
 for(i in seq_along(yy))Rr(47,yy[i],1.2,k*c(n0,n1,n2+n3)[i],c("#A18CB9",violet,teal)[i])
 Rr(47,yy[3],1.2,k,amber)
 Tt(17.6,29.6,"Sterol set\n27",7.5,"right",violet,TRUE)
 Tt(17.6,59,"Other\nreplicated\ngenes (15)",7.0,"right",teal,TRUE)
 Tt(50.1,yy[1]+k*n0/2,"No hit (23)",7.5,"left")
 Tt(50.1,yy[2]+k*n1/2,"One study (3)",7.5,"left")
 Tt(50.1,yy[3]+k*(n2+n3)/2,"Two studies (16)",7.5,"left")
 Tt(24.0,50.4,"SQLE",8,"left","#BF661F",TRUE);L(33.0,49,36.7,47.6,"#BF661F",.72)
 P(96,6.6,.75,teal,teal);Tt(98,6.6,"Both screens",6.8,"left");P(120,6.6,.75,violet,violet);Tt(122,6.6,"Sterol set",6.8,"left");P(140,6.6,.82,amber,amber,23);Tt(142,6.6,"SQLE",6.8,"left")
 # Cross-study matched primary depleted/serum-starved effects, 487 complete observations.
 x0<-92.8; x1<-178; y0<-12.4; y1<-59
 px<-function(x)rng(x,-4,3.8,x0,x1);py<-function(y)rng(y,-2.8,1.6,y1,y0)
 for(t in c(-2,-1,0,1)){L(x0,py(t),if(t==1)x0+.75 else x1,py(t),if(t==0)"#9BADB0" else gridc,if(t==0).85 else .45);Tt(x0-2,py(t),t,6.8,"right")}
 for(t in c(-4,-2,0,2)){L(px(t),y0,px(t),y1,if(t==0)"#9BADB0" else gridc,if(t==0).85 else .45);Tt(px(t),y1+2.5,t,6.8)}
 L(x0,y1,x1,y1);L(x0,y0,x0,y1)
 Tt(82,35.2,"HepG2 KO effect (log₂)",7.8,rot=90);Tt((x0+x1)/2,66.8,"HuH7 KO effect (log₂)",7.8)
 basep<-!(flag(pairs$recurrent_lipid_program_member)|flag(pairs$both_fixed))
 P(px(pairs$effect_Emmer[basep]),py(pairs$effect_Hamilton[basep]),.54,"#A4B9BD","#D4E0E1",21,.35)
 for(g in c("rep","sterol","sqle")){
 i<-switch(g,rep=flag(pairs$both_fixed),sterol=flag(pairs$recurrent_lipid_program_member),sqle=pairs$gene_key=="SQLE")
 color<-switch(g,rep=teal,sterol=violet,sqle=amber)
 P(px(pairs$effect_Emmer[i]),py(pairs$effect_Hamilton[i]),if(g=="sqle")1.4 else 1.00,color,color,if(g=="sqle")23 else 21,.55)
 }
 offsets<-list(SQLE=c(1.3,-4.7),LSS=c(-2.8,-6.5),SREBF2=c(2.0,5.5),EBP=c(-7.8,-8.9),LDLR=c(2.4,-.3))
 for(g in names(offsets)){
 z<-pairs[pairs$gene_key==g,];o<-offsets[[g]]; x<-px(z$effect_Emmer);y<-py(z$effect_Hamilton)
 clr<-if(g=="SQLE")"#A55212" else if(g=="LDLR")"#247A79" else "#695190"
 L(x,y,x+o[1],y+o[2],clr,.52);Tt(x+o[1]+sign(o[1])*1.15,y+o[2],g,7,if(o[1]>0)"left" else "right",clr,TRUE)
 }
 # Ranked evidence matrix in three blocks. Source FDR drives symbols rather than color intensity.
 tag(1.2,75,"c")
 aa<-c("Emmer\ndepleted","Emmer\nrich","Hamilton\nKO","Hamilton\nCRISPRa","Sterol\nlink")
 for(bl in 0:2){
  bx<-3.3+bl*60; Tt(bx+3.7,85,"Rank",6.4,"right",mute);Tt(bx+6.8,85,"Gene",6.8,"left",mute)
  cx<-bx+c(27.8,34.2,42.1,48.6,55)
  Tt(mean(cx[1:2]),79.4,"HuH7",7,"centre",ink,TRUE);Tt(mean(cx[3:4]),79.4,"HepG2",7,"centre",ink,TRUE)
  L(cx[1]-2.5,81.6,cx[2]+2.5,81.6,"#C4D5D7");L(cx[3]-2.5,81.6,cx[4]+2.5,81.6,"#C4D5D7")
  for(j in 1:5)Tt(cx[j],85,c("LD","LR","KO","Act.","Set")[j],6.7)
  for(i in seq_len(9)){
   ix<-9*bl+i;g<-ranks$gene_key[ix]; y<-91+(i-1)*3.85
   if(g=="SQLE") Rr(bx-.7,y-1.72,58.1,3.44,"#FFF0D8") else if(i%%2==0)Rr(bx-.7,y-1.72,58.1,3.44,"#F3F7F7")
   Tt(bx+3.7,y,ix,6.9,"right",mute); Tt(bx+6.8,y,g,7.5,"left",if(g=="SQLE")"#AA520F" else ink,g=="SQLE")
   for(j in 1:5){
    r<-ev[ev$gene_key==g & ev$assay==aa[j],];stopifnot(nrow(r)==1)
    if(j==5){if(flag(ranks$recurrent_lipid_program_member[ix]))P(cx[j],y,.90,violet,violet,23) else L(cx[j]-.45,y,cx[j]+.45,y,"#ACBABC",.63)
    } else if(is.na(r$q)){L(cx[j]-.65,y,cx[j]+.65,y,"#758B92",.71)
    } else if(r$q<.05){sg<-r$effect>0;P(cx[j],y,.96,if(sg)teal else blue,if(sg)teal else blue,if(sg)24 else 25)
    } else P(cx[j],y,.7,"#78939A","white",21,.65)
   }
  }
 }
 sy<-129; P(5,sy,.9,teal,teal,24);Tt(7.2,sy,"Increased uptake",7.3,"left");P(37.5,sy,.9,blue,blue,25);Tt(39.7,sy,"Decreased uptake",7.3,"left")
 P(72.5,sy,.7,"#78939A","white",21);Tt(74.5,sy,"FDR ≥ 0.05",7.3,"left");L(100.8,sy,102.4,sy,"#758B92",.8);Tt(104,sy,"Unavailable",7.3,"left")
 P(130.8,sy,.9,violet,violet,23);Tt(133,sy,"Recurrent sterol set",7.3,"left")
 # The same drug colors are carried across the two expression panels. 
 tag(1.2,138,"d");tag(77,138,"e")
 x0<-15.5;x1<-67;y0<-148;y1<-184
 hx<-function(x)rng(log10(x),log10(.04),log10(10),x0+1,x1-1);hy<-function(y)rng(y,-1.25,2.35,y1,y0)
 for(t in c(-1,0,1,2)){L(x0,hy(t),x1,hy(t),if(t==0)soft else gridc,.55);Tt(x0-2,hy(t),t,6.7,"right")}
 L(x0,y0,x0,y1);L(x0,y1,x1,y1)
 for(t in c(.04,.12,.37,1.11,3.33,10)){Tt(hx(t),y1+2.7,format(t,trim=TRUE),6.4)}
 Tt(4.5,166,"SQLE expression (L1000 z)",7.6,rot=90);Tt(41,192.1,"Drug concentration (µM)",7.4)
 styles<-c(LJP005=21,PCLB003=24,LJP009=23)
 for(project in names(styles)){
  z<-hep[hep$project==project,];z<-z[order(z$dose_uM),]; col<-unname(drugcol[z$drug[1]])
  grid.lines(u(hx(z$dose_uM)),v(hy(z$z)),gp=gpar(col=col,lwd=1.15,lty=if(project=="PCLB003")2 else 1))
  P(hx(z$dose_uM),hy(z$z),1.08,col,"white",styles[[project]],1.0)
 }
 for(i in 1:3){x<-c(6,30,54)[i];pr<-names(styles)[i];P(x,198,1,if(i==3)drugcol[2] else drugcol[1],"white",styles[[pr]],.8); Tt(x+2.1,198,pr,6.8,"left"); Tt(x+2.1,201.2,if(i==3)"Alectinib" else "Crizotinib",6.3,"left",mute)}
 x0<-91.1;x1<-180;y0<-148;y1<-184;ey<-function(x)rng(x,-2.45,.86,y1,y0)
 xpos<-seq(95.3,175.4,length.out=10)
 Rr((xpos[8]+xpos[9])/2+0.2,y0,x1-(xpos[8]+xpos[9])/2-.2,y1-y0,"#F3F0F8")
 for(t in c(-2,-1,0)){L(x0,ey(t),x1,ey(t),if(t==0)soft else gridc,.65);Tt(x0-1.7,ey(t),t,6.8,"right")}
 L(x0,y0,x0,y1);L(x0,y1,x1,y1)
 Tt(79.4,166.5,"SQLE difference (log₂)",7.7,rot=90)
 ids<-c(rep(c("CUTO8","CUTO9","CUTO29","YU1077"),each=2),"A925L","H2228")
 hrs<-c(rep(c(6,24),4),216,216)
 for(i in seq_along(xpos)){
  z<-tum[tum$cell_line==ids[i] & tum$duration_h==hrs[i],]
  for(j in seq_len(nrow(z))){
    delta<-c(Alectinib=-1.6,Brigatinib=0,Lorlatinib=1.6)[z$drug[j]]
    xx<-xpos[i]+delta; col<-drugcol[z$drug[j]]
    L(xx,ey(z$ci_low[j]),xx,ey(z$ci_high[j]),col,.74)
    P(xx,ey(z$effect[j]),.90,col,if(flag(z$sig[j]))col else "white",21,.83)
  }
  Tt(xpos[i],187,if(hrs[i]<100)paste0(hrs[i]," h")else "9 d",6.5)
 }
 for(i in 1:4){
  k<-2*i-1;L(xpos[k]-3.4,189.5,xpos[k+1]+3.4,189.5,soft,.55)
  Tt(mean(xpos[k:(k+1)]),192.2,ids[k],6.4)
 }
 Tt(xpos[9],192.2,ids[9],6.4);Tt(xpos[10],192.2,ids[10],6.4)
 for(i in 1:3){x<-c(94,121,149)[i];d<-c("Alectinib","Brigatinib","Lorlatinib")[i];P(x,198,.90,drugcol[d],drugcol[d]);Tt(x+2.2,198,d,7.0,"left")}
}
svglite(file.path(base,"Figure_4.svg"),width=W/25.4,height=H/25.4,bg="white");draw();dev.off()
cairo_pdf(file.path(base,"Figure_4.pdf"),width=W/25.4,height=H/25.4,family="Times New Roman",bg="white");draw();dev.off()
ragg::agg_png(file.path(base,"Figure_4_preview.png"),width=W,height=H,units="mm",res=180,background="white");draw();dev.off()




if (file.exists(file.path(base,"qa/layout.R"))) source(file.path(base,"qa/layout.R"),encoding="UTF-8")
