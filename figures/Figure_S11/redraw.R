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


pose<-read.csv('S14/S14a_redocking.csv');pair<-read.csv('S14/S14b_matched_controls.csv');rank<-read.csv('S14/S14c_score_sensitivity.csv');rank$name<-rank$drug;rank_cols<-c('cnn_affinity_rank','vina_rank','vinardo_rank')
config <- c("6C6N protonated","6C6N neutral","6C6P protonated","6C6P neutral")
pose$y <- match(paste(pose$receptor,pose$state_id),config)
pose$y_seed <- pose$y + c("101"=-.12,"202"=0,"303"=.12)[as.character(pose$seed)]
yscale <- function() scale_y_continuous(breaks=1:4,labels=config,limits=c(.55,4.5),expand=c(0,0))
toptheme <- theme(panel.grid.major.y=element_line(colour=guide_gray,size=.35))
a <- ggplot(pose,aes(rmsd_A,y_seed)) +
    geom_point(size=2.25,shape=21,stroke=.35,colour="#655A98",fill="#A99ADF") +
    yscale() + scale_x_continuous(limits=c(0,1.25),breaks=c(0,.4,.8,1.2),expand=c(0,0)) +
    labs(x="Redocked ligand RMSD (Å)",y=NULL) + toptheme

pair$y <- match(paste(pair$receptor,pair$state),config)
pair$reference <- ifelse(pair$comparator=="terbinafine","Terbinafine","Inactive analogue")
pair$yr <- pair$y + ifelse(pair$reference=="Terbinafine",.09,-.09)
b <- ggplot(pair,aes(delta_pK,yr)) +
    geom_vline(xintercept=0,linetype=2,colour="#577183",size=.4) +
    geom_segment(aes(x=0,xend=delta_pK,yend=yr,colour=reference),size=.65,show.legend=FALSE) +
    geom_point(aes(fill=reference,shape=reference),colour=ink,stroke=.35,size=2.45) +
    scale_fill_manual(values=c("Inactive analogue"="#8FC5D8","Terbinafine"="#F4B461")) +
    scale_colour_manual(values=c("Inactive analogue"="#8FC5D8","Terbinafine"="#F4B461"),guide="none") +
    scale_shape_manual(values=c("Inactive analogue"=21,"Terbinafine"=23)) +
    yscale() + scale_x_continuous(limits=c(-.28,2.44),breaks=c(0,.5,1,1.5,2),expand=c(0,0)) +
    labs(x="Predicted pK difference",y=NULL) + toptheme +
    theme(axis.text.y=element_blank(),axis.ticks.y=element_blank(),axis.line.y=element_blank(),
          legend.position="top",legend.justification="left")

method <- c("GNINA","Vina","Vinardo")
long <- do.call(rbind,lapply(seq_along(rank_cols),function(i)
  data.frame(drug=rank$name,score=rank[[rank_cols[i]]],x=i)))
long$label <- c(belumosudil="Belumosudil",terbinafine="Terbinafine")[long$drug]
focal <- subset(long,!is.na(label))
other <- subset(long,is.na(label))
ranks <- c(1,10,20,30,40,45)
cplot <- ggplot() +
    geom_segment(data=data.frame(score=ranks),aes(x=.96,xend=3,y=score,yend=score),
                 size=.28,colour=guide_gray) +
    geom_line(data=other,aes(x,score,group=drug),colour="#BCC9D2",size=.27,alpha=.66) +
    geom_line(data=focal,aes(x,score,group=drug,colour=label),size=.95) +
    geom_point(data=focal,aes(x,score,fill=label),shape=21,stroke=.40,colour="white",size=2.9) +
    geom_text(data=subset(focal,x==3),aes(3.05,score,label=label,colour=label),hjust=0,
              family=family,size=3.15,show.legend=FALSE) +
    scale_colour_manual(values=highlight,guide="none") + scale_fill_manual(values=highlight,guide="none") +
    scale_x_continuous(limits=c(.96,3.46),breaks=1:3,labels=method,expand=c(0,0)) +
    scale_y_reverse(limits=c(45.9,.1),breaks=ranks,expand=c(0,0)) +
    labs(x=NULL,y="Rank among 45 drugs")
fig <- a+b+cplot+plot_layout(design="AB\nCC",heights=c(1,1.25))+
       plot_annotation(tag_levels="a")

ggplot2::ggsave('Supplementary_Figure_S11.pdf',plot=fig,device=grDevices::cairo_pdf,width=183,height=131,units='mm',family='Times New Roman',bg='white')
