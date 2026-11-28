#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(Matrix);library(data.table);library(jsonlite);library(edgeR);library(limma)})
root <- normalizePath(Sys.getenv('REPRO_PROJECT'));out<-file.path(root,'results/analysis_v8/immune')
md<-fread(cmd=paste('gzip -dc --',shQuote(file.path(out,'cell_analysis_metadata.tsv.gz'))))
genes<-readLines(file.path(out,'all_features.txt'));pb<-list();samp<-list()
for(p in sort(unique(md$patient_id))){
 cat(p,'\n');flush.console();x<-as(readMM(file.path(out,paste0(p,'_immune_counts.mtx'))),'dgCMatrix')
 m<-fread(file.path(out,paste0(p,'_immune_metadata.tsv')));a<-md[match(m$cell_id,cell_id)];stopifnot(identical(a$cell_id,m$cell_id))
 for(comp in c('Macrophage','Monocyte','CD8')){
  ix<-which(a$compartment_v8==comp);stopifnot(length(ix)>0)
  nm<-paste(p,comp,sep=':');pb[[nm]]<-Matrix::rowSums(x[,ix,drop=FALSE]);samp[[nm]]<-data.table(sample=nm,patient_id=p,group=unique(a$group),compartment=comp,cells=length(ix))
 }
 rm(x);gc(verbose=FALSE)
}
counts<-do.call(cbind,pb);rownames(counts)<-genes;sm<-rbindlist(samp);stopifnot(identical(colnames(counts),sm$sample))
fwrite(data.table(gene=genes,counts,check.names=FALSE),file.path(out,'immune_patient_pseudobulk_counts.tsv.gz'),sep='\t',compress='gzip');fwrite(sm,file.path(out,'immune_patient_pseudobulk_samples.tsv'),sep='\t')
sets<-fromJSON(file.path(root,'inputs/analysis_v8/immune/module_definitions.json'),simplifyVector=FALSE)$modules
fmap<-fread(file.path(root,'inputs/analysis_v1/single_cell/HGNC_Ensembl_feature_mapping.tsv'));approved<-unique(fmap[mapping_status=='unique_approved_ensembl',analysis_feature_key])
summary<-list();allcamera<-list()
for(comp in c('Macrophage','Monocyte','CD8')){
 ix<-which(sm$compartment==comp);group<-factor(sm$group[ix],levels=c('WT','ALK'));design<-model.matrix(~group)
 y<-DGEList(counts[genes%in%approved,ix]);keep<-filterByExpr(y,design=design);y<-y[keep,,keep.lib.sizes=FALSE];y<-calcNormFactors(y);y<-estimateDisp(y,design,robust=TRUE);fit<-glmQLFit(y,design,robust=TRUE);test<-glmQLFTest(fit,coef=2)
 result<-as.data.table(topTags(test,n=Inf,sort.by='none')$table,keep.rownames='gene');result[,compartment:=comp];fwrite(result,file.path(out,paste0(comp,'_edgeR_QL_all_genes.tsv')),sep='\t')
 logcpm<-cpm(y,log=TRUE,prior.count=2);fwrite(data.table(gene=rownames(logcpm),logcpm,check.names=FALSE),file.path(out,paste0(comp,'_TMM_logCPM.tsv')),sep='\t')
 v<-voom(y,design,plot=FALSE);idx<-lapply(sets,function(s)which(rownames(y)%in%s$genes));names(idx)<-sapply(sets,function(s)s$id);idx<-idx[lengths(idx)>=5]
 cam<-camera(v,index=idx,design=design,contrast=2,inter.gene.cor=.01,sort=FALSE);cam<-as.data.table(cam,keep.rownames='module');cam[,compartment:=comp];allcamera[[comp]]<-cam
 summary[[comp]]<-list(cells=sum(sm$cells[ix]),patients=ncol(y),genes_tested=nrow(y),FDR05_genes=sum(result$FDR<.05),normalization='TMM',test='edgeR QL robust, design~ALK group',library_sizes=as.list(setNames(y$samples$lib.size,sm$sample[ix])),norm_factors=as.list(setNames(y$samples$norm.factors,sm$sample[ix])))
}
fwrite(rbindlist(allcamera),file.path(out,'immune_pseudobulk_CAMERA_all_modules.tsv'),sep='\t');write_json(summary,file.path(out,'pseudobulk_summary.json'),auto_unbox=TRUE,pretty=TRUE);capture.output(sessionInfo(),file=file.path(out,'pseudobulk_R_sessionInfo.txt'));cat('COMPLETE\n')
