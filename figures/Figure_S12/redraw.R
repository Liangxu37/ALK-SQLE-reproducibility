library(ggplot2)
library(patchwork)
library(grid)

family <- "Times New Roman"
highlight <- c(Belumosudil="#1596A4", Terbinafine="#C47A18")
ink <- "#26384A"
purple <- "#8271BC"
guide_gray <- "#E5EAF0"
theme_set(theme_classic(base_family=family, base_size=8.8) +
  theme(axis.line=element_line(colour="#637482",size=.30),
        axis.ticks=element_line(colour="#637482",size=.28),
        axis.ticks.length=unit(1.1,"mm"), axis.text=element_text(colour=ink,size=8.2),
        axis.title=element_text(colour=ink,size=9.2), axis.title.x=element_text(margin=margin(t=5)),
        axis.title.y=element_text(margin=margin(r=4)), text=element_text(colour=ink),
        axis.text.x=element_text(margin=margin(t=3)), axis.text.y=element_text(margin=margin(r=3)),
        legend.title=element_blank(), legend.text=element_text(size=8.3),
        legend.margin=margin(0,0,0,0), legend.box.margin=margin(0,0,0,0),
        legend.key=element_rect(fill="white",colour=NA),
        plot.tag=element_text(family=family,face="bold",size=13,colour=ink),
        plot.margin=margin(2,8,4,3), plot.background=element_rect(fill="white",colour=NA)))


trace<-read.csv('S15/S15ab_250ps_medians.csv');contacts<-read.csv('S15/S15c_pocket_residue_contacts.csv');reps<-read.csv('S15/S15de_trajectory_summaries.csv');seeds<-c(17117,27117,37117);drugs<-c('belumosudil','terbinafine')
trace$trajectory <- factor(match(trace$seed,seeds))
stopifnot(nrow(trace)==40*nrow(reps))
display <- c(belumosudil="Belumosudil",terbinafine="Terbinafine")
limits <- c(0,max(trace$ligand_heavy_RMSD_A)*1.04)
traceplot <- function(drug) {
    data <- trace[trace$drug==drug,]
    ggplot(data,aes(production_time_ns,ligand_heavy_RMSD_A,linetype=trajectory))+
      geom_line(colour=highlight[display[drug]],size=.60) +
      scale_linetype_manual(values=c("solid","42","13"),guide="none") +
      scale_x_continuous(limits=c(0,10),breaks=seq(0,10,2),expand=c(0,0)) +
      scale_y_continuous(limits=limits,expand=c(0,0)) +
      labs(x="Production time (ns)",y=paste(display[drug],"RMSD (Å)")) +
      theme(panel.grid.major.y=element_line(size=.3,colour=guide_gray))
}
a <- traceplot("belumosudil")
b <- traceplot("terbinafine")

residue_order <- sort(unique(contacts$residue_id))
labels <- unique(contacts[,c("residue_id","residue_name")])
labels <- labels[match(residue_order,labels$residue_id),]
labels <- as.character(labels$residue_id)
site_metrics <- do.call(rbind,lapply(split(contacts,interaction(contacts$drug,contacts$residue_id,drop=TRUE)),
  function(x) data.frame(drug=x$drug[1],residue_id=x$residue_id[1],low=min(x$contact_fraction_4A)*100,
                         high=max(x$contact_fraction_4A)*100,median=median(x$contact_fraction_4A)*100)))
site_metrics$x <- match(site_metrics$residue_id,residue_order)+ifelse(site_metrics$drug=="belumosudil",-.13,.13)
site_metrics$label <- display[site_metrics$drug]
plot_contacts <- ggplot(site_metrics,aes(x=x,y=median,colour=label)) +
    geom_hline(yintercept=c(0,25,50,75,100),colour=guide_gray,size=.3) +
    geom_segment(aes(y=low,yend=high,xend=x),size=.62) +
    geom_point(size=1.55,stroke=.25,shape=21,aes(fill=label),colour=ink) +
    scale_colour_manual(values=highlight,guide="none") + scale_fill_manual(values=highlight,guide="none") +
    scale_y_continuous(limits=c(-1,101),breaks=c(0,25,50,75,100),expand=c(0,0)) +
    scale_x_continuous(breaks=seq_along(labels),labels=labels,expand=expansion(add=.58)) +
    labs(x="SQLE residue number",y="Pocket contact (%)")+
    theme(axis.text.x=element_text(size=7.3))

reps$lab <- unname(display[reps$drug])
reps$y <- c(Terbinafine=1,Belumosudil=2)[reps$lab]+c(-.14,0,.14)[match(reps$seed,seeds)]
ys <- function() scale_y_continuous(limits=c(.56,2.44),breaks=1:2,
                                    labels=c("Terbinafine","Belumosudil"),expand=c(0,0))
detail <- rbind(data.frame(reps[,c("lab","y","seed")],occupancy=reps$Y195_hbond_occupancy*100,
                        definition="Hydrogen bond"),
             data.frame(reps[,c("lab","y","seed")],occupancy=reps$Y195_polar_3p5A_occupancy*100,
                        definition="Polar proximity"))
d <- ggplot() +
    geom_segment(data=reps,aes(y=y,yend=y,x=Y195_hbond_occupancy*100,
                               xend=Y195_polar_3p5A_occupancy*100,colour=lab),size=.52) +
    geom_point(data=detail,aes(occupancy,y,colour=lab,shape=definition),size=1.95,stroke=.55)+
    scale_shape_manual(values=c("Hydrogen bond"=16,"Polar proximity"=1),guide="none")+
    scale_colour_manual(values=highlight,guide="none")+
    scale_x_continuous(limits=c(-3,103),breaks=c(0,25,50,75,100),expand=c(0,0))+
    ys()+labs(x="Tyr195 contact (%)",y=NULL)
e <- ggplot(reps,aes(MMGBSA_mean_kcal_mol,y,colour=lab))+
    geom_point(size=2.25) + scale_colour_manual(values=highlight,guide="none")+
    scale_x_continuous(expand=expansion(mult=c(.1,.1))) + ys()+
    labs(x="MM/GBSA energy (kcal/mol)",y=NULL)+
    theme(axis.text.y=element_blank(),axis.line.y=element_blank(),axis.ticks.y=element_blank())
fig <- a+b+plot_contacts+d+e+plot_layout(design="AB\nCC\nDE",heights=c(1,1.2,.75))+
       plot_annotation(tag_levels="a")

ggplot2::ggsave('Supplementary_Figure_S12.pdf',plot=fig,device=grDevices::cairo_pdf,width=183,height=181,units='mm',family='Times New Roman',bg='white')
