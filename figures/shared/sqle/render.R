# Render Figures 7 and 8 from the numerical source archive and extracted DCD frames.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) >= 2)
base <- normalizePath(args[1]); output <- normalizePath(args[2],mustWork=FALSE)
dir.create(output,recursive=TRUE,showWarnings=FALSE)
dir.create(file.path(output,"qa"),showWarnings=FALSE)
source(file.path(base,"established_panels.R"),local=TRUE)
# Use a separate viewport for every label to preserve each selectable text run in
# Cairo PDF, including successive axis labels that use identical font settings.
txt <- function(x,y,s,sz=8,col=ink,just="left",bold=FALSE,rot=0) {
    params<-gpar(fontfamily=font,fontface=if(bold)"bold" else "plain",fontsize=sz,col=col)
    grot<-textGrob(s,just=just,rot=rot,gp=params)
    ww<-max(convertWidth(grobWidth(grot),"mm",valueOnly=TRUE),2.4)
    hh<-max(convertHeight(grobHeight(grot),"mm",valueOnly=TRUE),2.4)
    pushViewport(viewport(x=mm(x),y=mm(H-y),width=mm(2*ww+2.4),height=mm(2*hh+2.4),clip="on"))
    grid.draw(grot);popViewport()
}
fontfiles <- file.path(Sys.getenv("FIGURE_FONT_DIR"),c("times.ttf","timesbd.ttf","timesi.ttf","timesbi.ttf"))
if(all(file.exists(fontfiles)) && !grepl("times",basename(systemfonts::match_font("Times New Roman")$path),ignore.case=TRUE)) systemfonts::register_font("Times New Roman",plain=fontfiles[1],bold=fontfiles[2],italic=fontfiles[3],bolditalic=fontfiles[4])
rd <- tab("S14a_redocking.csv"); controls <- tab("S14b_matched_controls.csv")
sensitivity <- tab("S14c_score_sensitivity.csv"); time_med <- tab("S15ab_250ps_medians.csv")
snap <- tab("dcd_snapshot_atoms.csv"); sbond <- tab("dcd_snapshot_bonds.csv")
hit <- tab("dcd_snapshot_checks.csv")
stopifnot(nrow(hit)==18,nrow(rd)==12,nrow(sensitivity)==45,
          max(abs(hit$snapshot_RMSD_A-hit$archived_RMSD_A))<.004,
          max(abs(hit$snapshot_Y195_nearest_A-hit$archived_Y195_A))<.004)
time_colors <- c("#57AADC","#EA9548","#754FB3")
labelR <- c("R1","R2","R3"); seeds <- c(17117,27117,37117)
axisx <- function(x0,x1,yy,at,lab,format=function(i) as.character(i),size=7){
    sc<-lin(range(at),c(x0,x1));ln(x0,yy,x1,yy,slate,.55)
    for(v in at) { ln(sc(v),yy,sc(v),yy+.85,slate,.48);txt(sc(v),yy+3.1,format(v),size,slate,"centre") }
    txt((x0+x1)/2,yy+7.9,lab,7.6,ink,"centre")
}
calibration <- function(){
    letter(1,134,"d")
    txt(4,140,"Native inhibitor",7.1,slate)
    txt(39.2,140,"Redocking",8.1,ink,"centre",TRUE);txt(70.3,140,"Active − analogue",7.6,ink,"centre",TRUE)
    sx<-lin(c(0,1.5),c(31.5,49.7)); sy<-lin(c(-.1,.5),c(59.3,83))
    rows<-c(146,152,158,164); names<-c("NB-598","NB-598","Cmpd-4″","Cmpd-4″"); states<-c("neutral","protonated","neutral","protonated")
    for(i in 1:4){
        y<-rows[i]; rx<-if(i<=2)"6C6P" else "6C6N"
        txt(4,y,names[i],7.4,ink); txt(17,y,if(i%%2)"N" else "+",7.3,slate)
        ll<-subset(rd,receptor==rx&state_id==states[i]);ll<-ll[order(ll$seed),]
        ln(sx(0),y,sx(1.5),y,rule,.4);ln(sy(-.1),y,sy(.5),y,rule,.4)
        for(j in 1:3)dot(sx(ll$rmsd_A[j]),y+c(-.72,0,.72)[j],.60,if(i<=2)"#608FB8" else "#A38ACB",NA)
        q<-subset(controls,receptor==rx&state==states[i]&grepl("_ia",comparator))
        ln(sy(0),y,sy(q$delta_pK),y,if(q$delta_pK>0)tealDark else amberDark,1.25)
        dot(sy(q$delta_pK),y,.9,if(q$delta_pK>0)teal else amber,"white",.35)
    }
    ln(sy(0),143.7,sy(0),166.2,muted,.58,2)
    axisx(31.5,49.7,168,c(0,.5,1,1.5),"RMSD (Å)",size=6.7)
    axisx(59.3,83,168,c(-.1,.1,.3,.5),"Δ predicted pK",size=6.7)
    txt(4,181.8,"N, neutral     +, protonated",7,slate)
    letter(90,134,"e")
    sx2<-c(106,137,168); sy2<-lin(c(1,45),c(142,168)); rankcols<-c("cnn_affinity_rank","vina_rank","vinardo_rank")
    for(i in 1:nrow(sensitivity)) {
        yy<-as.numeric(sensitivity[i,rankcols]);path(sx2,sy2(yy),"#DFE7EB",.45)
    }
    for(i in 1:3)ln(sx2[i],sy2(1),sx2[i],sy2(45),rule,.45)
    for(i in c(1,15,30,45)){txt(102.2,sy2(i),i,6.9,slate,"right");ln(104.8,sy2(i),106,sy2(i),muted,.48)}
    txt(95.6,155,"Rank",7.6,ink,"centre",rot=90)
    for(n in c("belumosudil","terbinafine")){
        z<-sensitivity[sensitivity$drug==n,];vals<-as.numeric(z[1,rankcols]);cc<-if(n=="belumosudil")teal else amber
        path(sx2,sy2(vals),cc,1.6);dot(sx2,sy2(vals),.95,cc,"white",.5)
    }
    for(i in 1:3){txt(sx2[i],172,c("GNINA","Vina","Vinardo")[i],7.6,ink,"centre");ln(sx2[i],168,sx2[i],168.9,muted,.45)}
    dot(105,181.8,.85,teal);txt(107.4,181.8,"Belumosudil",7.4,tealDark)
    dot(140,181.8,.85,amber);txt(142.4,181.8,"Terbinafine",7.4,amberDark)
}
snapshots <- function(){
    letter(1,4,"a")
    for(j in 1:3){x0<-c(55,86,116)[j];ln(x0,4.6,x0+5,4.6,time_colors[j],1.9);txt(x0+7,4.6,c("0.01 ns","5 ns","10 ns")[j],7.4,ink)}
    positions<-c(37.5,94,150.5); ys<-c(25,56.5); sc<-2.05
    ln(9,42.8,177,42.8,rule,.55)
    for(k in 1:2) {
      drug<-c("belumosudil","terbinafine")[k]; dark<-if(k==1)tealDark else amberDark
      txt(3.8,ys[k]+2.0,tools::toTitleCase(drug),8.4,dark,"center",TRUE,90)
      for(j in 1:3){
        xc<-positions[j];yc<-ys[k]
        if(k==1)txt(xc,10.4,labelR[j],7.6,slate,"center",TRUE)
        x<-function(v)xc+sc*(v-.25);y<-function(v)yc-sc*(v+.35)
        # A grey Tyr195 side chain from this trajectory's first saved frame provides orientation.
        for(group in c("Tyr195","ligand")){
          refids<-if(group=="Tyr195")0 else c(0,499,999)
          for(f in refids) {
            dat<-snap[snap$drug==drug&snap$seed==seeds[j]&snap$frame==f&snap$group==group,]
            bond<-sbond[sbond$drug==drug & sbond$group==group,]
            a1<-match(bond$atom1,dat$atom_id);a2<-match(bond$atom2,dat$atom_id)
            cc<-if(group=="Tyr195")"#BDCDD4" else time_colors[match(f,c(0,499,999))]
            width<-if(group=="Tyr195")1.12 else c(2.0,1.65,1.18)[match(f,c(0,499,999))]
            ln(x(dat$u[a1]),y(dat$v[a1]),x(dat$u[a2]),y(dat$v[a2]),cc,width)
            if(group=="Tyr195"){
                oh<-dat[dat$atom_name=="OH",];dot(x(oh$u),y(oh$v),.52,"#C57682")
            }
          }
        }
      }
    }
    ln(19,75.8,19+5*sc,75.8,slate,.9);txt(31.4,75.8,"5 Å",7.1,slate)
    ln(146,75.8,150.5,75.8,"#ADBFCA",1.2);txt(152.2,75.8,"Tyr195",7.2,slate)
}
rmsd <- function(){
    letter(1,83,"b")
    for(k in 1:2){
        drug<-c("belumosudil","terbinafine")[k]
        lo<-c(15,103)[k]; hi<-lo+69.5; xx<-lin(c(0,10),c(lo,hi));yy<-lin(c(0,3),c(111,90))
        txt(lo,83.4,tools::toTitleCase(drug),8.2,if(k==1)tealDark else amberDark,bold=TRUE)
        for(v in 0:3){ln(lo,yy(v),hi,yy(v),rule,.4);txt(lo-1.6,yy(v),v,6.9,slate,"right")}
        pal<-if(k==1)c("#9BDCD6","#45B8AE","#087875") else c("#F6C585","#E8A04F","#AC651E")
        for(j in 1:3){
            dd<-time_med[time_med$drug==drug&time_med$seed==seeds[j],];dd<-dd[order(dd$production_time_ns),]
            path(xx(dd$production_time_ns),yy(dd$ligand_heavy_RMSD_A),pal[j],.86)
            lk<-lo+37+(j-1)*11;ln(lk,83.4,lk+3.3,83.4,pal[j],1.3);txt(lk+4,83.4,labelR[j],6.9,slate)
        }
        ln(lo,90,lo,111,slate,.53)
        axisx(lo,hi,111,seq(0,10,2),"Production time (ns)",size=6.8)
        txt(lo-10.8,100.5,"Ligand RMSD (Å)",7.5,ink,"center",rot=90)
    }
}
# The R-grid figure uses fixed physical coordinates. DeviceLoc obtains comparable
# rectangles on the final PDF device, preserving millimetres and physical scale.
write_layout <- function(id, rects, groups){
    panels<-lapply(names(rects),function(n){
        r<-rects[[n]]
        lb<-deviceLoc(mm(r[1]),mm(H-r[4]),valueOnly=TRUE)
        rt<-deviceLoc(mm(r[2]),mm(H-r[3]),valueOnly=TRUE)
        list(id=n,bbox_pt=unname(c(lb$x,lb$y,rt$x,rt$y)*72))
    })
    manifest<-list(schema_version=1L,backend="r-grid",figure=list(width_pt=W/25.4*72,height_pt=H/25.4*72),panels=panels,row_groups=groups,exemptions=list())
    jsonlite::write_json(manifest,file.path(output,"qa",paste0(id,"_layout.json")),auto_unbox=TRUE,pretty=TRUE)
}
draw7 <- function(measure=FALSE) {
    grid.newpage();library_plot();affinity();letter(1,59.5,"c");band(6.4,draw_pocket_insets);calibration()
    if(measure)write_layout("Figure_7",
        list(a=c(15,84.5,10,47),b=c(103,172.5,10,47),c=c(2.5,179.5,62.4,125.4),
             c1=c(55+28+2.27*c(-10.5,11.1),98.4-2.27*8.8,98.4+2.27*9.1),
             c2=c(119+28+2.27*c(-10.5,11.1),98.4-2.27*8.8,98.4+2.27*9.1)),list(c("a","b"),c("c1","c2")))
}
draw8 <- function(measure=FALSE){
    grid.newpage();snapshots();rmsd();contacts();hbond_time();energy()
    if(measure)write_layout("Figure_8",list(a1=c(11.5,63.5,12,42.5),a2=c(68,120,12,42.5),a3=c(124.5,176.5,12,42.5),a4=c(11.5,63.5,43.5,74),a5=c(68,120,43.5,74),a6=c(124.5,176.5,43.5,74),b1=c(15,84.5,90,111),b2=c(103,172.5,90,111),c=c(10,180,130,156),d=c(14,79,177,209),e=c(110,175,177,209)),list(c("a1","a2","a3"),c("a4","a5","a6"),c("b1","b2"),c("d","e")))
}
width_mm <- 183
W <- width_mm
review_dpi <- 134 # on-screen QA preview
figure_ids<-if(length(args)>2)as.integer(args[3]) else c(7L,8L)
stopifnot(all(figure_ids %in% 7:8))
for(num in figure_ids){
    H<-if(num==7)187 else 224
    active<-if(num==7)draw7 else draw8
    letter<-if(num==7)function(x,y,s)txt(x,y,s,12.7,bold=TRUE) else function(x,y,s){
        if(y==124)s<-"c"
        if(y==171)s<-if(x==1)"d" else "e"
        txt(x,y,s,12.7,bold=TRUE)
    }
    nm<-file.path(output,paste0("Figure_",num))
    cairo_pdf(paste0(nm,".pdf"),width=W/25.4,height=H/25.4,family=font,bg="white"); active(TRUE);dev.off()
    svglite::svglite(paste0(nm,".svg"),width=W/25.4,height=H/25.4,bg="white");active();dev.off()
    ragg::agg_png(paste0(nm,".png"),width=W,height=H,units="mm",res=330,background="white");active();dev.off()
    ragg::agg_png(paste0(nm,"_review.png"),width=W,height=H,units="mm",res=review_dpi,background="white");active();dev.off()
}

