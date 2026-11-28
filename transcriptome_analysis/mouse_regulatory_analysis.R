root <- normalizePath(Sys.getenv('REPRO_PROJECT'));.libPaths(c(file.path(root,'R_library'),.libPaths()))
suppressPackageStartupMessages({library(data.table);library(limma);library(jsonlite)})
setDTthreads(2);set.seed(20261105)
I<-file.path(root,'inputs/analysis_v8/hepatic');O<-file.path(root,'results/analysis_v8/hepatic');P<-file.path(root,'inputs/analysis_v3/pathway_regulation')
stopifnot(file.info(file.path(I,'mouse_human_homology.tsv'))$size==15112913)
hom<-fread(file.path(I,'mouse_human_homology.tsv'));setnames(hom,c('DB Class Key','NCBI Taxon ID','Symbol'),c('homology_group','taxon','symbol'))
hh<-unique(hom[taxon==9606,.(homology_group,human_symbol=symbol)]);mm<-unique(hom[taxon==10090,.(homology_group,mouse_symbol=symbol)])
map<-merge(hh,mm,by='homology_group',allow.cartesian=TRUE);map<-map[,if(uniqueN(human_symbol)==1&&uniqueN(mouse_symbol)==1).SD,by=homology_group]
map<-map[!duplicated(human_symbol)&!duplicated(mouse_symbol)];fwrite(map,file.path(O,'mouse_human_one_to_one_orthologs.tsv'),sep='\t')
obj<-readRDS(file.path(O,'mouse_analysis_objects.rds'));genes<-obj$y$genes
gmap<-merge(genes[,c('gene_id','gene_name')],map,by.x='gene_name',by.y='mouse_symbol');gmap<-as.data.table(gmap)
setorder(gmap,human_symbol,gene_id);gmap<-gmap[!duplicated(human_symbol)];fwrite(gmap,file.path(O,'mouse_tested_gene_ortholog_map.tsv'),sep='\t');ix<-match(gmap$gene_id,rownames(obj$y));v<-obj$voom[ix,];rownames(v)<-gmap$human_symbol
lcpm<-fread(file.path(O,'mouse_logCPM.tsv'));x<-as.matrix(lcpm[match(gmap$gene_id,lcpm$gene_id),-1]);rownames(x)<-gmap$human_symbol
z<-(x-rowMeans(x))/apply(x,1,sd);z[!is.finite(z)]<-0
net<-fread(file.path(P,'collectri_signed_approved.tsv'));sizes<-net[,.(defined=.N,measured=sum(target%in%rownames(z))),by=source];sizes[,coverage:=measured/defined];sizes[,testable:=measured>=15&coverage>=.5]
fwrite(sizes,file.path(O,'mouse_TF_coverage.tsv'),sep='\t')
scores<-t(vapply(sizes[testable==TRUE,source],function(tf){a<-net[source==tf&target%in%rownames(z)];colMeans(z[a$target,,drop=FALSE]*a$mor)},numeric(ncol(x))))
colnames(scores)<-colnames(x)
f<-eBayes(lmFit(scores,obj$design),robust=TRUE);tt<-as.data.table(topTable(f,coef=2,number=Inf,sort.by='none'),keep.rownames='TF');tt<-merge(tt,sizes,by.x='TF',by.y='source')
fwrite(tt[order(adj.P.Val)],file.path(O,'mouse_TF_signed_footprint_full.tsv'),sep='\t');fwrite(data.table(TF=rownames(scores),scores),file.path(O,'mouse_TF_scores.tsv'),sep='\t')
pw<-fromJSON(file.path(P,'frozen_reactome_hgnc.json'),simplifyVector=FALSE)$pathways
pw<-Filter(function(p)isTRUE(p$annotation_eligible),pw)
ps<-setNames(lapply(pw,function(p)unlist(p$genes)),vapply(pw,function(p)p$id,character(1)))
catg<-rbindlist(lapply(pw,function(p){n<-sum(unlist(p$genes)%in%rownames(x));data.table(pathway=p$id,name=p$name,defined=length(p$genes),measured=n,coverage=n/length(p$genes))}))
catg[,testable:=measured>=15&coverage>=.5];idx<-lapply(ps[catg[testable==TRUE,pathway]],function(g)which(rownames(x)%in%g))
cam<-camera(v,index=idx,design=obj$design,contrast=2,inter.gene.cor=.01,sort=FALSE)
cam<-merge(data.table(pathway=rownames(cam),cam),catg,by='pathway')
fwrite(cam[order(FDR)],file.path(O,'mouse_human_harmonized_Reactome_CAMERA.tsv'),sep='\t');fwrite(catg,file.path(O,'mouse_human_harmonized_pathway_coverage.tsv'),sep='\t')
de<-fread(file.path(O,'mouse_gene_DE_full.tsv'));de<-merge(de,map,by.x='gene_name',by.y='mouse_symbol');fwrite(de,file.path(O,'mouse_gene_DE_human_orthologs.tsv'),sep='\t')
write_json(list(orthology='MGI HOM_MouseHumanSequence.rpt downloaded20261105; one human and one mouse symbol per homology group',one_to_one_pairs=nrow(map),measured_human_orthologs=nrow(x),TFs_tested=nrow(tt),TF_FDR05=sum(tt$adj.P.Val<.05),human_pathways_tested=nrow(cam),human_pathways_FDR05=sum(cam$FDR<.05),method='Signed target z-score means per sample; limma robust eBayes; BH across tested TFs; human ortholog CAMERA uses fixed 0.01 intergene correlation'),file.path(O,'mouse_regulatory_summary.json'),pretty=TRUE,auto_unbox=TRUE)
print(tt[order(adj.P.Val)][1:15,.(TF,logFC,adj.P.Val,measured)]);print(cam[grepl('Cholesterol biosynthesis',name),])
