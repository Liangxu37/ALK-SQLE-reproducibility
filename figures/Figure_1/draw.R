library(grid)
library(svglite)
library(ragg)
library(jsonlite)
setwd(commandArgs(trailingOnly=TRUE)[1])
W <- 183; H <- 180
ink <- '#172F3B'; gray <- '#586D75'; line <- '#CDDADF'
teal <- '#138F98'; coral <- '#D66643'; purple <- '#7956A6'
family <- 'Times New Roman'
lip <- read.csv('data/all124_lipids.csv')
host <- read.csv('data/host_all1257.csv')
conds <- read.csv('data/host_condition_programmes.csv')
clin <- read.csv('data/CROWN.csv')
stopifnot(all(lip$lorlatinib_median>0 & lip$untreated_median>0))
lip$effect <- log2(lip$lorlatinib_median/lip$untreated_median)
stopifnot(max(abs(lip$effect-lip$log2_ratio_recalculated))<1e-10)
colors <- c(TG='#EF9964', ChoE='#9579C6', DG='#58BFAF', PC='#67AACE', LPC='#62C7CB', PE='#E394A8', SM='#96BA89')
cl <- names(colors)
names_show <- c(TG='TG',ChoE='CE',DG='DG',PC='PC',LPC='LPC',PE='PE',SM='SM')
nup <- sum(lip$effect>0)
u <- function(x) unit(x,'mm')
# Layout uses millimetres from the top left of the printed sheet.
tx <- function(x,y,s,size=7,adj='left',color=ink,face='plain',rot=0)
    grid.text(s,u(x),u(H-y),just=c(adj,'centre'),rot=rot,gp=gpar(fontfamily=family,fontsize=size,fontface=face,col=color))
seg <- function(x,y,xx,yy,col=line,lwd=.55,lty=1)
    grid.segments(u(x),u(H-y),u(xx),u(H-yy),gp=gpar(col=col,lwd=lwd,lty=lty,lineend='butt'))
poly <- function(x,y,fill,border=NA,lwd=.35)
    grid.polygon(u(x),u(H-y),gp=gpar(fill=fill,col=border,lwd=lwd,linejoin='round'))
dot <- function(x,y,r,col,border=NA,lwd=.4)
    grid.circle(u(x),u(H-y),u(r),gp=gpar(fill=col,col=border,lwd=lwd))
rect <- function(x,y,width,height,fill)
    grid.rect(u(x),u(H-y),u(width),u(height),just=c('left','top'),gp=gpar(fill=fill,col=NA))
label <- function(x,y,s) tx(x,y,s,10.5,face='bold')
wilson <- function(x,n){
    z=qnorm(.975);p=x/n;center=(p+z^2/(2*n))/(1+z^2/n)
    h=z*sqrt(p*(1-p)/n+z^2/(4*n^2))/(1+z^2/n); c(center-h,center+h)
}
clin$p1 <- clin$lorlatinib_events/clin$lorlatinib_n
clin$p0 <- clin$crizotinib_events/clin$crizotinib_n
clin$diff <- clin$p1-clin$p0
for(i in 1:nrow(clin)) {
    r=clin[i,];a=wilson(r$lorlatinib_events,r$lorlatinib_n);b=wilson(r$crizotinib_events,r$crizotinib_n)
    clin$lo[i]=r$diff-sqrt((r$p1-a[1])^2+(b[2]-r$p0)^2)
    clin$hi[i]=r$diff+sqrt((a[2]-r$p1)^2+(r$p0-b[1])^2)
}
draw_clin <- function(){
    label(3,5,'a')
    tx(155,5,'Difference (95% CI)',7.3,'centre')
    for(i in 1:2){
        r=clin[i,]; y=c(12.5,29.5)[i]
        tx(4,y+2,r$event,8.7,face='bold')
        for(k in 1:2){
            yy=y+(k-1)*5.7; pct=c(r$p1,r$p0)[k]; co=c(coral,teal)[k]
            tx(43,yy,c('Lorlatinib','Crizotinib')[k],7.1)
            rect(61,yy-1.5,47,3,'#EAF0F1');rect(61,yy-1.5,47*pct,3,co)
            count=c(r$lorlatinib_events,r$crizotinib_events)[k];den=c(r$lorlatinib_n,r$crizotinib_n)[k]
            tx(110.3,yy,sprintf('%d/%d (%.1f%%)',count,den,100*pct),7.1)
        }
        tx(156,y,sprintf('+%.1f pp',100*r$diff),13,'centre',ink,'bold')
        tx(156,y+5.8,sprintf('%.1f to %.1f',100*r$lo,100*r$hi),7,'centre',gray)
    }
    seg(3,41,180,41)
}
arc <- function(cx,cy,r,from,to,col,lwd=.55){
    theta=seq(from,to,length.out=max(4,ceiling(abs(to-from)*25)))
    grid.lines(u(cx+r*sin(theta)),u(H-cy+r*cos(theta)),gp=gpar(col=col,lwd=lwd,lineend='butt'))
}
draw_lipid <- function(){
    label(3,52,'b')
    cx=46;cy=90; r0=18.6; scale=7.1
    space=.069; step=(2*pi-length(cl)*space)/nrow(lip);theta=-.16
    for(level in c(0,1)) arc(cx,cy,r0+level*scale,0,2*pi,if(level==0)'#81939A' else '#DCE3E5',if(level==0).7 else .45)
    for(k in cl){
        z=lip[lip$lipid_class==k,];z=z[order(z$total_carbons,z$double_bonds,z$lipid),]
        from=theta;to=from+nrow(z)*step; color=colors[[k]]
        for(i in seq_len(nrow(z))){
            ang=seq(theta+.075*step,theta+.925*step,length.out=5);r1=r0+scale*z$effect[i]
            poly(cx+c(r0*sin(ang),r1*sin(rev(ang))),cy-c(r0*cos(ang),r1*cos(rev(ang))),color)
            theta=theta+step
        }
        # A separate rim segment per lipid also gives a visual denominator.
        for(ix in 1:nrow(z)){
            tt=seq(from+(ix-.95)*step,from+(ix-.05)*step,length.out=4)
            poly(cx+c(32.6*sin(tt),33.1*sin(rev(tt))),cy-c(32.6*cos(tt),33.1*cos(rev(tt))),color)
        }
        mid=(from+to)/2; rot= -mid*180/pi
        while(rot < -180) rot=rot+360
        while(rot>180) rot=rot-360
        if(rot>90) rot=rot-180
        if(rot< -90) rot=rot+180
        group_label=if(k %in% c('TG','ChoE')) sprintf('%s  %d/%d',names_show[[k]],sum(z$effect>0),nrow(z)) else names_show[[k]]
        tx(cx+35.6*sin(mid),cy-35.6*cos(mid),group_label,7,'centre',ink,'bold',rot)
        theta=theta+space
    }
    tx(cx,cy-2,sprintf('%d/124',nup),14.5,'centre',ink,'bold')
    tx(cx,cy+4,'lipids increased',7.5,'centre')
}
draw_conc <- function(){
    label(94,52,'c')
    seg(102,52,106,52,'#84979A',1.3);dot(104,52,.7,'white','#60777C',.75);tx(107.5,52,'Untreated',6.8)
    seg(133,52,137,52,coral,1.3);dot(135,52,.7,coral);tx(139,52,'Lorlatinib',6.8)
    trans=function(x) 116+(log2(x)-1.5)*60/(7.1-1.5)
    for(x in c(4,8,16,32,64,128)) seg(trans(x),63,trans(x),117,'#E5ECEE',.48)
    for(k in seq_along(c('TG','ChoE'))){
        group=c('TG','ChoE')[k];z=lip[lip$lipid_class==group,];z=head(z[order(z$untreated_median,decreasing=TRUE),],3)
        for(i in 1:3){
            r=z[i,]; y=c(66,94)[k]+(i-1)*8
            tx(95,y,sub('ChoE','CE',r$lipid,fixed=TRUE),7.0)
            seg(trans(r$untreated_median),y-1.1,trans(r$lorlatinib_median),y+1.1,'#A7B8BD',.65)
            for(arm in c('untreated','lorlatinib')){
                yy=y+if(arm=='untreated') -1.1 else 1.1
                co=if(arm=='untreated') '#74898E' else coral
                lim=trans(as.numeric(unlist(r[paste0(arm,c('_q1','_median','_q3'))])))
                seg(lim[1],yy,lim[3],yy,co,1.4)
                seg(lim[1],yy-.52,lim[1],yy+.52,co,.65);seg(lim[3],yy-.52,lim[3],yy+.52,co,.65)
                dot(lim[2],yy,.87,if(arm=='untreated') 'white' else co,co,.85)
            }
        }
    }
    for(t in c(4,8,16,32,64,128)){x=trans(t);seg(x,116.6,x,117.5,'#89999C',.55);tx(x,119.3,t,6.3,'centre',gray)}
    tx(146,126.5,'Median concentration (µmol/mg protein)',6.8,'centre')
}
draw_models <- function(){
    seg(3,136,180,136)
    label(3,142,'d')
    label(94,142,'e')
    tx(79,149,'Rank / 1,257',6.8,'centre',gray)
    focal=host$pathway=='R-HSA-191273'
    spec=c('crizotinib_LJP005_median_mean_z','crizotinib_PCLB003_median_mean_z','alectinib_LJP009_median_mean_z')
    vals=as.matrix(host[spec])
    lim=range(vals,finite=TRUE); xt=function(x) 34+(x-lim[1])*33/diff(lim)
    for(i in 1:3){
        v=vals[,i];stopifnot(all(is.finite(v))); den=density(v,from=lim[1],to=lim[2],n=256)
        y=155+(i-1)*9.1;am=4.9*den$y/max(den$y);x=xt(den$x)
        poly(c(x,rev(x)),c(y-am,rep(y,length(x))),'#B1DADD')
        seg(xt(lim[1]),y,xt(lim[2]),y,'#849B9F',.45)
        xhit=xt(v[focal]);seg(xhit,y+.6,xhit,y-4.8,coral,1.4);dot(xhit,y-4.8,.62,coral)
        tx(3.8,y-1.2,c('Crizotinib','Crizotinib','Alectinib')[i],6.9);tx(3.8,y+2,c('LJP005','PCLB003','LJP009')[i],6.1,color=gray)
        tx(79,y-1.0,as.character(rank(-v,ties.method='min')[focal]),8,'centre',ink,'bold')
    }
    for(x in c(-1,0,1)) if(x>=lim[1] && x<=lim[2]){seg(xt(x),173.2,xt(x),174.1,'#89999C',.55);tx(xt(x),177.4,x,6.1,'centre',gray)}
    tx(51,183,'Pathway score',6.6,'centre')
    y=ifelse(host$mouse_Direction=='Up',1,-1)*-log10(host$mouse_FDR)
    ok=which(is.finite(y));n=length(ok);stopifnot(n==1155)
    fx=function(k)111+log10(k)/3*63;yp=function(z)166-1.8*z
    for(d in c(1,-1)){
        vv=sort(abs(y[ok][y[ok]*d>0]),decreasing=TRUE)*d
        xp=fx(seq_along(vv))
        poly(c(xp[1],xp,tail(xp,1)),c(yp(0),yp(vv),yp(0)),if(d<0)'#A993C6' else '#54AAA5')
    }
    seg(110,yp(0),175.8,yp(0),'#7D9196',.55)
    for(t in c(-5,0,5)){tx(108,yp(t),t,6.2,'right',gray)}
    tx(98.3,166,'Signed −log₁₀(q)',6.5,'centre',rot=90)
    for(v in c(1,10,100,1000)){seg(fx(v),177,fx(v),177.9,'#89999C',.55);tx(fx(v),180.5,v,6.2,'centre',gray)}
    tx(144,185.7,'Rank within direction (log scale)',6.6,'centre')
    stopifnot(y[focal]==max(y[ok]))
    dot(fx(1),yp(y[focal]),1.05,coral)
    seg(fx(1)+1.2,yp(y[focal]),121,150.0,coral,.65)
    tx(122.2,150,'Cholesterol synthesis   1/1,155',7.1,'left',ink,'bold')
    dot(6,188,.62,coral);tx(8,188,'Cholesterol biosynthesis',6.4,color=gray)
}
draw <- function(){
    grid.newpage();grid.rect(gp=gpar(fill='white',col=NA))
    draw_clin()
    pushViewport(viewport(y=unit(.5,'npc')+u(5)))
    draw_lipid();draw_conc()
    popViewport()
    pushViewport(viewport(y=unit(.5,'npc')+u(12)))
    draw_models()
    popViewport()
    measured=list()
    for(p in list(c('a',3,180,2,41),c('b',3,89,44,122.5),c('c',94,180,44,122.5),c('d',3,89,127,178),c('e',94,180,127,178))){
        z=as.numeric(p[-1]);ll=deviceLoc(u(z[1]),u(H-z[4]),valueOnly=TRUE);ur=deviceLoc(u(z[2]),u(H-z[3]),valueOnly=TRUE)
        measured[[p[1]]]=list(id=p[1],bbox_pt=72*c(ll$x,ll$y,ur$x,ur$y))
    }
    measured
}
write.csv(clin,'data/clinical_contrasts.csv',row.names=FALSE)
cairo_pdf('opening.pdf',width=W/25.4,height=H/25.4,family='Times New Roman');m=draw();dev.off()
write_json(list(schema_version=1,backend='r-grid',figure=list(width_pt=W*72/25.4,height_pt=H*72/25.4),panels=unname(m),
                row_groups=list(list(id='lipids',panels=c('b','c')),list(id='pathways',panels=c('d','e'))),
                column_groups=list(list(id='left',panels=c('b','d')),list(id='right',panels=c('c','e')))),
           'alignment-layout.json',auto_unbox=TRUE,pretty=TRUE)
svglite('opening.svg',width=W/25.4,height=H/25.4,system_fonts=list(serif=family,sans=family));invisible(draw());dev.off()
agg_png('opening.png',width=W,height=H,units='mm',res=320);invisible(draw());dev.off()
