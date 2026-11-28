# Rebuild the vector panels from the source files shipped beside this script.
suppressPackageStartupMessages(library(grid))
args <- commandArgs(trailingOnly=TRUE)
base <- if (length(args)) normalizePath(args[1]) else getwd()
src <- file.path(base, "data")
tab <- function(nm) read.csv(file.path(src,nm), check.names=FALSE,stringsAsFactors=FALSE)
asbool <- function(x) tolower(x)=="true"
screen <- tab("a_parent_scores.csv")
ranks <- tab("b_ranked_affinity.csv")
atoms <- tab("c_pocket_atoms.csv"); bonds <- tab("c_pocket_bonds.csv")
distances <- subset(tab("c_pose_distances.csv"), asbool(shown))
res <- tab("crystal_pocket_contact_occupancy.csv")
fr <- tab("production_frames.csv"); fr$hb <- asbool(fr$Y195_ligand_Hbond)
en <- tab("endpoint_energy_frames.csv")
metrics <- tab("replicate_metrics.csv")
meta <- jsonlite::fromJSON(file.path(src,"source_provenance.json"))
stopifnot(nrow(screen)==943,nrow(ranks)==45,sum(asbool(screen$literature_activity_reference))==3,
          sum(nzchar(screen$structural_selection_reasons))==42,nrow(fr)==6000,nrow(en)==600,nrow(res)==144)
screen$pct <- (943-rank(screen$best_qualified_score,ties.method="average"))/942*100
W <- 183; H <- 233
mm <- function(x) unit(x,"mm")
ink <- "#263A47"; slate <- "#536C79"; muted <- "#8B9FAB"; rule <- "#D6E4E9"; ocean <- "#176A93"
teal <- "#169F9A"; tealDark <- "#087D79"; amber <- "#EF9A39"; amberDark <- "#AC5F12"
lilac <- "#A28ACD"; blue <- "#4D88BA"
font <- "Times New Roman"
txt <- function(x,y,s,sz=8,col=ink,just="left",bold=FALSE,rot=0) {
  grid.text(s,x=mm(x),y=mm(H-y),just=just,rot=rot,gp=gpar(fontfamily=font,fontface=if(bold)"bold" else "plain",fontsize=sz,col=col))
}
ln <- function(x,y,u,v,col=slate,lw=.7,lt=1){
  grid.segments(mm(x),mm(H-y),mm(u),mm(H-v),gp=gpar(col=col,lwd=lw,lty=lt,lineend="round"))
}
path <- function(x,y,col,lw=1,lt=1) grid.lines(mm(x),mm(H-y),gp=gpar(col=col,lwd=lw,lty=lt,lineend="round",linejoin="round"))
poly <- function(x,y,fill,border=NA,lw=.2) grid.polygon(mm(x),mm(H-y),gp=gpar(fill=fill,col=border,lwd=lw,linejoin="round"))
dot <- function(x,y,r,color,edge=NA,lw=.55) grid.circle(mm(x),mm(H-y),r=mm(r),gp=gpar(fill=color,col=edge,lwd=lw))
triangle <- function(x,y,r,c) poly(x+c(-r,r,0),y+c(r*.65,r*.65,-r),c)
letter <- function(x,y,s) txt(x,y,s,12.7,bold=TRUE)
blend <- function(a,b,t) rgb(t(col2rgb(a)*(1-t)+col2rgb(b)*t)/255)
tag <- function(x,y,s,col=ink) txt(x,y,s,8.0,col,bold=TRUE)
lin <- function(lim,dest) function(z) dest[1]+(z-lim[1])/diff(lim)*diff(dest)
axes <- function(pos,xlim,ylim,xt,yt,xlab,ylab) {
  x<-lin(xlim,pos[1:2]); y<-lin(ylim,rev(pos[3:4]))
  ln(pos[1],y(yt),pos[2],y(yt),rule,.4)
  ln(pos[1],pos[3],pos[1],pos[4],slate,.62);ln(pos[1],pos[4],pos[2],pos[4],slate,.62)
  for(i in seq_along(xt)){txt(x(xt[i]),pos[4]+3.1,xt[i],7.1,just="centre");ln(x(xt[i]),pos[4],x(xt[i]),pos[4]+.9)}
  for(i in seq_along(yt)){txt(pos[1]-1.7,y(yt[i]),yt[i],7.1,just="right");ln(pos[1]-.8,y(yt[i]),pos[1],y(yt[i]))}
  txt(mean(pos[1:2]),pos[4]+7.8,xlab,8.0,just="centre")
  txt(pos[1]-12.1,mean(pos[3:4]),ylab,7.8,just="centre",rot=90)
  list(x=x,y=y)
}
library_plot <- function() {
  letter(1,4,"a")
  tag(9,4.3,"943 drug parents")
  dot(36,4.3,.82,lilac);txt(38,4.3,"42 nominees",7.3)
  triangle(59.5,4.3,1,amber);txt(61.5,4.3,"3 references",7.3)
  # A fixed two-dimensional KDE of the measured scores underlies the exact positions.
  pos<-c(15,84.5,10,47); x<-lin(c(2,58),pos[1:2]);y<-lin(c(0,100),rev(pos[3:4]))
  den<-MASS::kde2d(screen$parent_heavy_atoms,screen$pct,n=88,lims=c(2,58,0,100),h=c(12,24))
  cuts<-max(den$z)*c(.04,.18,.38,.62,.83)
  ib<-isoband::isobands(den$x,den$y,t(den$z),levels_low=cuts,levels_high=c(cuts[-1],Inf))
  cols<-c("#F1F8FA","#E4F2F5","#CCE5EA","#ACD6DE","#88C2CD")
  for(j in seq_along(ib)){
    z<-ib[[j]]
    if(length(z$x))grid.path(mm(x(z$x)),mm(H-y(z$y)),id=z$id,rule="evenodd",gp=gpar(col=NA,fill=cols[j]))
  }
  xy<-axes(pos,c(2,58),c(0,100),c(10,20,30,40,50),c(0,25,50,75,100),"Parent heavy atoms","Primary docking percentile")
  XX<-x(screen$parent_heavy_atoms); YY<-y(screen$pct)
  dot(XX,YY,.30,"#689BA7")
  struct<-nzchar(screen$structural_selection_reasons); refs<-asbool(screen$literature_activity_reference)
  dot(XX[struct],YY[struct],.77,lilac,"#725999",.38)
  for(j in which(refs)) triangle(XX[j],YY[j],1.05,amber)
  for(n in c("belumosudil","terbinafine")) {
    j<-which(screen$preferred_name==n); stopifnot(length(j)==1)
    col<-if(n=="belumosudil")tealDark else amberDark
    dot(XX[j],YY[j],1.44,NA,"white",1.5)
    dot(XX[j],YY[j],1.44,NA,col,.97)
    if(n=="belumosudil"){
      path(c(XX[j]+1.15,XX[j]+3,69.4),c(YY[j]-.7,7.8,7.8),col,.58)
      txt(70,7.8,"Belumosudil",7.3,col,bold=TRUE)
    }else{
      path(c(XX[j]-1.35,XX[j]-4,30.2),c(YY[j]-.15,7.9,7.9),col,.58)
      txt(29.6,7.9,"Terbinafine",7.3,col,"right",TRUE)
    }
  }

}
affinity <- function(){
  letter(90,4,"b");txt(177.6,4.3,"n = 45 drugs",7.6,slate,"right")
  pos<-c(103,172.5,10,47)
  xy<-axes(pos,c(2.7,8.8),c(2.7,8.8),3:8,3:8,"GNINA predicted pK, 6C6N","GNINA predicted pK, 6C6P")
  x<-xy$x;y<-xy$y
  XX<-x(ranks[["6C6N_cnn_affinity_pK_hierarchical"]]);YY<-y(ranks[["6C6P_cnn_affinity_pK_hierarchical"]])
  ln(x(2.7),y(2.7),x(8.8),y(8.8),"#95A8B5",.6,2)
  dot(XX,YY,.92,"#A6BFCE","white",.5)
  for(n in c("belumosudil","terbinafine")){
    j<-which(ranks$name==n); col<-if(n=="belumosudil")tealDark else amberDark
    dot(XX[j],YY[j],1.52,if(n=="belumosudil")teal else amber,"white",.6)
    if(n=="belumosudil"){
      path(c(XX[j]-1.4,XX[j]-3,149),c(YY[j],11.4,11.4),col,.55)
      txt(148.5,11.3,"Belumosudil  ·  1/45",8.1,col,"right",TRUE)
    }else{
      path(c(XX[j]+1.3,XX[j]+4,151),c(YY[j]+.3,35,35),col,.55)
      txt(152,35,"Terbinafine  ·  31/45",7.5,col,"left",TRUE)
    }
  }
}

# Crystallographic chain A backbone. The secondary structure comes from the HELIX/SHEET
# records. Ribbon edges follow the local projected carbonyl vector perpendicular to the tangent.
pdb<-readLines(file.path(src,"6C6P.pdb"))
pa<-pdb[substr(pdb,1,6)=="ATOM  " & substr(pdb,22,22)=="A" & substr(pdb,17,17)%in%c(" ","A")]
backbone<-data.frame(i=as.integer(substr(pa,23,26)),at=trimws(substr(pa,13,16)),res=trimws(substr(pa,18,20)),
                      x=as.numeric(substr(pa,31,38)),y=as.numeric(substr(pa,39,46)),z=as.numeric(substr(pa,47,54)))
coord<-c("x","y","z")
ca<-subset(backbone,at=="CA")
co<-subset(backbone,at=="C");ox<-subset(backbone,at=="O")
ca$ss<-"coil"
for(l in pdb[startsWith(pdb,"HELIX ") & substr(pdb,20,20)=="A"])
  ca$ss[ca$i>=as.integer(substr(l,22,25)) & ca$i<=as.integer(substr(l,34,37))]<-"helix"
for(l in pdb[startsWith(pdb,"SHEET ") & substr(pdb,22,22)=="A"])
  ca$ss[ca$i>=as.integer(substr(l,23,26)) & ca$i<=as.integer(substr(l,34,37))]<-"strand"
proj<-function(v)sweep(as.matrix(v),2,meta$projection_origin_A)%*%meta$projection_basis_columns
normrow<-function(a)a/pmax(sqrt(rowSums(a*a)),1e-8)
spline3<-function(t,v,u)sapply(1:3,function(i)spline(t,v[,i],xout=u,method="natural")$y)
ribbon<-function(){
  xyz<-as.matrix(ca[,coord]); oxv<-as.matrix(ox[match(ca$i,ox$i),coord])-as.matrix(co[match(ca$i,co$i),coord])
  segments<-cumsum(c(TRUE,diff(ca$i)!=1 | sqrt(rowSums(diff(xyz)^2))>4.8))
  shapes<-list();zord<-c()
  for(g in unique(segments)){
    ix<-which(segments==g);if(length(ix)<3)next
    xx<-xyz[ix,,drop=FALSE];vv<-oxv[ix,,drop=FALSE]
    # Orient successive peptide planes coherently through a sheet or alpha turn.
    for(j in seq.int(2,nrow(vv))) if(sum(vv[j,]*vv[j-1,])<0)vv[j,]<- -vv[j,]
    t<-seq_len(nrow(xx));u<-seq(1,max(t),length.out=(max(t)-1)*4+1)
    mid<-spline3(t,xx,u); side<-spline3(t,vv,u)
    tang<-normrow(rbind(diff(mid),tail(diff(mid),1)))
    side<-normrow(side-tang*rowSums(tang*side))
    kind<-ca$ss[ix][round(u)]
    width<-ifelse(kind=="helix",1.26,ifelse(kind=="strand",1.22,.28))
    for(j in which(kind=="strand")){
      last<-min(c(which(seq_along(u)>j & kind!="strand"),length(u)+1))
      nleft<-last-j
      if(nleft<=6) width[j]<-1.95*nleft/6
    }
    A<-proj(mid-side*width);B<-proj(mid+side*width)
    for(j in seq_len(nrow(A)-1)){
      piece<-rbind(A[j,],B[j,],B[j+1,],A[j+1,]);z<-mean(piece[,3])
      base<-switch(kind[j],helix="#6396AA",strand="#9E88BC",coil="#A9BEC9")
      v1<-piece[2,]-piece[1,]; v2<-piece[4,]-piece[1,]
      nz<-abs(v1[1]*v2[2]-v1[2]*v2[1])/(sqrt(sum(v1^2))*sqrt(sum(v2^2))+.00001)
      tone<-blend(base,"white",max(.05,min(.70,.49-.36*nz-(z/100))))
      k<-length(shapes)+1;shapes[[k]]<-list(coords=piece,col=tone);zord[k]<-z
    }
  }
  list(shapes=shapes,order=order(zord))
}
ribbons<-ribbon()
# The cartoon, flavin cofactor and ligands all use the coordinate frame of the two local views.
whole<-function(){
  pts<-proj(ca[,coord]);xr<-range(pts[,1]);yr<-range(pts[,2]);q<-min(51/diff(xr),45/diff(yr))
  x<-function(u)27+q*(u-mean(xr));y<-function(v)90.5-q*(v-mean(yr))
  for(id in ribbons$order){s<-ribbons$shapes[[id]];k<-s$coords;poly(x(k[,1]),y(k[,2]),s$col,s$col,.28)}
  # The small-molecule locator is the cocrystallized inhibitor NB-598 itself.
  native<-pdb[startsWith(pdb,"HETATM") & substr(pdb,22,22)=="A" & trimws(substr(pdb,18,20))=="EMV" & trimws(substr(pdb,77,78))!="H"]
  P<-cbind(as.numeric(substr(native,31,38)),as.numeric(substr(native,39,46)),as.numeric(substr(native,47,54)))
  stopifnot(nrow(P)>15)
  K<-proj(P);D<-as.matrix(dist(P));j<-which(upper.tri(D)&D>1.12&D<1.75,arr.ind=TRUE)
  ln(x(K[j[,1],1]),y(K[j[,1],2]),x(K[j[,2],1]),y(K[j[,2],2]),"#AB5285",1.3)
  dot(x(K[,1]),y(K[,2]),.30,"#A2477C")
  ex<-x(K[which.max(K[,1]),1]);ey<-y(K[which.max(K[,1]),2])
  path(c(ex+.4,ex+4,46),c(ey,106.3,108),"#96557D",.65)
  txt(51,110.5,"NB-598",7.1,"#984D79","right")
  tag(3,64,"SQLE  ·  chain A"); txt(3,117,"6C6P",7.5,slate)
}
pocket<-function(drug,left){
  dark<-if(drug=="Belumosudil")tealDark else amberDark
  color<-if(drug=="Belumosudil")teal else amber
  dot(left+2.3,64,.95,color)
  txt(left+5,64,drug,9.5,dark,bold=TRUE)
  pick<-atoms$group %in% c("Phe495","Ile197","Leu324","Leu416","Leu473","FAD","Tyr195",drug)
  at<-atoms[pick,];bo<-bonds[bonds$group%in%at$group,]
  kk<-function(g,a)paste(g,a)
  i<-match(kk(bo$group,bo$atom1),kk(at$group,at$atom_id));j<-match(kk(bo$group,bo$atom2),kk(at$group,at$atom_id))
  # Fixed projection and spatial scale for both molecules.
  x<-function(u)left+28+u*2.27; y<-function(v)92.0-v*2.27
  X<-x(at$u);Y<-y(at$v)
  front<-at$group%in%c(drug,"Tyr195","FAD")
  col<-ifelse(at$group==drug,color,ifelse(at$group=="Tyr195","#708DA0",ifelse(at$group=="FAD","#A18CC6","#CBDAE0")))
  col[at$element=="N"&at$group==drug]<-"#4D76C1"
  col[at$element=="O"&at$group%in%c(drug,"Tyr195")]<-"#DA6C68"
  col[at$element=="O"&at$group=="FAD"]<-"#CC8C9D"
  lw<-ifelse(at$group==drug,3.5,ifelse(front,1.93,1.12))
  rad<-ifelse(at$group==drug,.74,ifelse(front,.45,.25))
  draw<-rbind(data.frame(type=1,k=seq_along(i),layer=front[i],depth=(at$depth[i]+at$depth[j])/2),
              data.frame(type=2,k=seq_along(X),layer=front,depth=at$depth+.06))
  for(a in order(draw$layer,draw$depth,draw$type)){
    l<-draw$k[a]
    if(draw$type[a]==1){
      m<-i[l];n<-j[l];mx<-(X[m]+X[n])/2;my<-(Y[m]+Y[n])/2
      ln(X[m],Y[m],mx,my,col[m],lw[m]);ln(mx,my,X[n],Y[n],col[n],lw[n])
      if(front[m]){ln(X[m]-.06,Y[m]-.07,mx-.06,my-.07,blend(col[m],"white",.24),lw[m]*.34)
                    ln(mx-.06,my-.07,X[n]-.06,Y[n]-.07,blend(col[n],"white",.24),lw[n]*.34)}
    }else { dot(X[l],Y[l],rad[l],col[l])
            if(front[l])dot(X[l]-.18*rad[l],Y[l]-.20*rad[l],.49*rad[l],blend(col[l],"white",.23)) }
  }
  g<-distances[tolower(drug)==distances$name,]
  q<-which(at$group==drug&at$atom_id==g$ligand_atom_index);o<-which(at$group=="Tyr195"&at$atom_name=="OH")
  stopifnot(length(q)==1,length(o)==1)
  t<-seq(.17,.81,length.out=5);dx<-X[o]-X[q];dy<-Y[o]-Y[q]
  ln(X[q]+t*dx,Y[q]+t*dy,X[q]+(t+.08)*dx,Y[q]+(t+.08)*dy,"#374C5E",1.05)
  mx<-mean(X[c(q,o)]);my<-mean(Y[c(q,o)])
  path(c(mx,mx-4,left+14.2),c(my+.5,110.4,112.8),slate,.55)
  txt(left+4.0,112.8,sprintf("%.2f Å",g$Y195_OH_nearest_polar_A),7.4,ink,"left")
  jj<-which(at$group=="Tyr195"&at$atom_name=="CA")
  path(c(X[jj],X[jj]+2,X[jj]+3.4),c(Y[jj]+1,Y[jj]+5,Y[jj]+5),"#849CAB",.55)
  txt(X[jj]+3.8,Y[jj]+5,"Tyr195",7.4)
  jj<-which(at$group=="FAD");f<-jj[which.max(at$v[jj])]
  txt(X[f]+2,Y[f]-.8,"FAD",7.2,"#8871A6")
}

contacts <- function(){
  letter(1,124,"d")
  dot(14,124,.95,teal);txt(16,124,"Belumosudil",7.7,tealDark)
  dot(41,124,.95,amber);txt(43,124,"Terbinafine",7.7,amberDark)
  txt(177,124,"Contact occupancy (%)",7.8,slate,"right")
  xx<-seq(14,177,length.out=24);mid<-143; amp<-13.0
  for(v in c(-1,-.5,0,.5,1))ln(10,mid-v*amp,180,mid-v*amp,if(v==0)"#ADBFCA" else rule,if(v==0).68 else .4)
  for(v in c(-1,0,1)){txt(8.4,mid-v*amp,abs(v)*100,6.7,slate,"right");ln(9.2,mid-v*amp,10,mid-v*amp,muted,.45)}
  inds<-sort(unique(res$residue_id))
  one<-c(PHE="F",GLN="Q",TYR="Y",ILE="I",LEU="L",PRO="P",THR="T",GLY="G",VAL="V",HIS="H")
  for(n in c("belumosudil","terbinafine")){
    u<-if(n=="belumosudil")1 else -1
    col<-if(u==1)teal else amber; pale<-blend(col,"white",.49)
    m<-sapply(inds,function(id)with(subset(res,drug==n&residue_id==id),mean(contact_fraction_4A)))
    for(k in seq_along(xx)){
      iy<-mid-u*amp*m[k]
      if(m[k]>0)poly(xx[k]+c(-2.26,2.26,2.26,-2.26),c(mid,mid,iy,iy),pale)
      ds<-subset(res,drug==n&residue_id==inds[k]); ds<-ds[order(ds$seed),]
      dot(xx[k]+c(-1.02,0,1.02),mid-u*amp*ds$contact_fraction_4A,.42,col)
      if(inds[k]==195)ln(xx[k]-2.25,iy,xx[k]+2.25,iy,if(u==1)tealDark else amberDark,.67)
    }
  }
  syms<-sapply(inds,function(i) paste0(one[res$residue_name[match(i,res$residue_id)]],i))
  for(k in seq_along(xx)){txt(xx[k],159.5,syms[k],6.8,if(inds[k]==195)"#694D86" else ink,"center",inds[k]==195);ln(xx[k],156.35,xx[k],157.1,muted,.4)}
  txt(94,164.5,"6C6P inhibitor-pocket residues",8.1,just="centre")
}
hbond_time<-function(){
  letter(1,171,"e")
  txt(14,171,"Tyr195 H-bond occupancy (%)",7.8,slate)
  txt(92,171,"10 ns",7.3,slate,"right")
  x<-lin(c(0,10),c(14,79))
  seeds<-sort(unique(fr$seed))
  rr<-c(179,183.6,188.2,198,202.6,207.2)
  for(i in seq_len(6)){
    nm<-if(i<=3)"belumosudil" else "terbinafine"; j<-(i-1)%%3+1
    col<-if(i<=3)teal else amber; dark<-if(i<=3)tealDark else amberDark
    if(j==1)txt(6,rr[i]-4.6,tools::toTitleCase(nm),7.1,dark,bold=TRUE)
    dat<-subset(fr,drug==nm & seed==seeds[j])
    # 25 saved 0.01-ns frames contribute to each 0.25-ns temporal bin.
    freq<-tapply(dat$hb,dat$frame%/%25,mean)
    time<-seq(0,10,length.out=length(freq)+1)
    xx<-x(rep(time,each=2)[-c(1,length(time)*2)])
    yy<-rr[i]+.8-3.2*rep(freq,each=2)
    ln(x(0),rr[i]+.8,x(10),rr[i]+.8,rule,.45)
    poly(c(xx,rev(range(xx))),c(yy,rep(rr[i]+.8,2)),col)
    txt(11.5,rr[i],paste0("R",j),6.5,slate,"right")
    meanocc<-100*mean(dat$hb)
    txt(92,rr[i],sprintf("%.1f%%",meanocc),7.5,dark,"right",TRUE)
  }
  ln(x(0),211.4,x(10),211.4,slate,.55)
  for(i in c(0,2,4,6,8,10)){ln(x(i),211.4,x(i),212.3);txt(x(i),214.6,i,6.7,slate,"center")}
  txt(mean(x(c(0,10))),219.2,"Production time (ns)",7.7,just="centre")
}
energy<-function(){
  letter(95,171,"f"); dot(112,171,.73,slate);txt(114,171,"Mean",7.1,slate);ln(129,171,134,171,slate,.95);txt(136,171,"Interquartile range",7.1,slate)
  xlim<-range(en[["DELTA TOTAL"]]); xlim<-c(floor(xlim[1]/5)*5,ceiling(xlim[2]/5)*5)
  x<-lin(xlim,c(110,175));seeds<-sort(unique(en$seed))
  rr<-c(179,183.6,188.2,198,202.6,207.2)
  for(i in seq_len(6)){
    nm<-if(i<=3)"belumosudil" else "terbinafine"; j<-(i-1)%%3+1
    col<-if(i<=3)teal else amber;dark<-if(i<=3)tealDark else amberDark
    if(j==1)txt(103,rr[i]-4.6,tools::toTitleCase(nm),7.1,dark,bold=TRUE)
    vals<-subset(en,drug==nm & seed==seeds[j])[["DELTA TOTAL"]]
    ref<-subset(metrics,drug==nm & seed==seeds[j])$MMGBSA_mean_kcal_mol
    stopifnot(length(vals)==100,abs(mean(vals)-ref)<1e-7)
    den<-density(vals,from=min(vals),to=max(vals),bw="nrd0",n=90)
    width<-1.75*den$y/max(den$y)
    poly(c(x(den$x),rev(x(den$x))),c(rr[i]-width,rev(rr[i]+width)),blend(col,"white",.46))
    quant<-quantile(vals,c(.25,.75));ln(x(quant[1]),rr[i],x(quant[2]),rr[i],dark,.9)
    dot(x(mean(vals)),rr[i],.72,dark,"white",.45)
    txt(108.5,rr[i],paste0("R",j),6.5,slate,"right")
  }
  ln(x(xlim[1]),211.4,x(xlim[2]),211.4,slate,.55)
  for(i in seq(ceiling(xlim[1]/10)*10,floor(xlim[2]/10)*10,by=10)){
    ln(x(i),211.4,x(i),212.3);txt(x(i),214.6,i,6.7,slate,"center")
  }
  txt(mean(x(xlim)),219.2,"MM/GBSA endpoint energy (kcal/mol)",7.7,just="centre")
}
units_per_A <- 2.27
cx <- proj(ca[,coord]); rx <- range(cx[,1]); ry <- range(cx[,2])
q <- min(51/diff(rx),45/diff(ry))
whole_x <- function(z) 27+q*(z-mean(rx))
whole_y <- function(z) 90.5-q*(z-mean(ry))
# The frame covers the XY field shown at right (same projected coordinates in Angstroms).
xlim <- c(-10.5,11.1); ylim <- c(-9.1,8.8)
projected_lig <- as.matrix(atoms[atoms$group%in%c('Belumosudil','Terbinafine'),c('u','v','depth')])
local_ids <- Filter(function(id){
    p<-ribbons$shapes[[id]]$coords; m<-colMeans(p)
    all(p[,1]>xlim[1] & p[,1]<xlim[2] & p[,2]>ylim[1] & p[,2]<ylim[2]) &&
        min(rowSums(sweep(projected_lig,2,m,'-')^2)) < 64
},ribbons$order)
stopifnot(length(local_ids)>10)
background <- function(left){
  for(id in local_ids){
    s<-ribbons$shapes[[id]]; xy<-s$coords
    tint<-blend(s$col,'white',.78)
    poly(left+28+units_per_A*xy[,1],92-units_per_A*xy[,2],tint,tint,.17)
  }
}
draw_pocket_insets <- function(){
  txt(7.2,53.1,'Crystal structure',8.7,ink,bold=TRUE);ln(2.5,56,51,56,rule,.65)
  txt(58,53.1,'Docked starting poses',8.7,ink,bold=TRUE);ln(58,56,179.5,56,rule,.65)
  ln(54.5,59,54.5,119,rule,.55)
  whole()
  lx<-whole_x(xlim[1]);rx0<-whole_x(xlim[2]);ty<-whole_y(ylim[2]);by<-whole_y(ylim[1])
  # Open corners keep the native ligand and the original molecular labels legible.
  d<-1.9; col<-'#9B5776'
  for(x in c(lx,rx0))for(y in c(ty,by)){
    ln(x,y,x+ifelse(x==lx,d,-d),y,col,.85);ln(x,y,x,y+ifelse(y==ty,d,-d),col,.85)
  }
  path(c(rx0,49,52.6),c(ty,70.5,70.5),col,.65)
  ln(51.5,69.8,52.6,70.5,col,.65);ln(51.5,71.2,52.6,70.5,col,.65)
  for(left in c(55,119)){
    background(left)
    pocket(if(left==55)'Belumosudil' else 'Terbinafine',left)
    barleft<-left+4.1
    ln(barleft,116.7,barleft+5*units_per_A,116.7,slate,.9)
    ln(barleft,116.2,barleft,117.2,slate,.6);ln(barleft+5*units_per_A,116.2,barleft+5*units_per_A,117.2,slate,.6)
    txt(barleft+5*units_per_A+1.7,116.7,'5 Å',7.3,slate)
  }
}
# Recalculate the stated interatomic distances from the underlying 3D coordinates.
for(n in c('Belumosudil','Terbinafine')){
  oxy <- as.numeric(atoms[atoms$group=='Tyr195' & atoms$atom_name=='OH',coord])
  ns <- subset(atoms,group==n & element=='N')
  rr <- sqrt(rowSums(sweep(as.matrix(ns[,coord]),2,oxy,'-')^2))
  ref<-distances[tolower(n)==distances$name,]
  stopifnot(abs(min(rr)-ref$Y195_OH_nearest_polar_A)<.0002)
}

# Page coordinates are millimeters from the upper-left. Displace complete panel bands
# as groups, retaining the geometry of every statistical panel and both pocket close-ups.
band <- function(down_mm, draw_band) {
  pushViewport(viewport(x=mm(0),y=mm(-down_mm),width=mm(W),height=mm(H),
                        just=c("left","bottom"),clip="off"))
  on.exit(popViewport())
  draw_band()
}
