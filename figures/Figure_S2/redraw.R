library(ggplot2)
library(patchwork)
p<-readRDS('final_plot_object.rds')

ggplot2::ggsave('Supplementary_Figure_S2.pdf',plot=p,device=grDevices::cairo_pdf,width=210,height=225,units='mm',family='Times New Roman',bg='white')
