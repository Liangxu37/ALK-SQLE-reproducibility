root <- normalizePath(Sys.getenv('REPRO_PROJECT'))
.libPaths(c(file.path(root,'R_library'),.libPaths()))
suppressPackageStartupMessages({library(data.table);library(edgeR);library(limma);library(jsonlite)})
setDTthreads(2);set.seed(20261105)
inp<-file.path(root,'inputs/analysis_v8/hepatic');out<-file.path(root,'results/analysis_v8/hepatic');dir.create(out,recursive=TRUE,showWarnings=FALSE)
d<-fread(file.path(inp,'GSE299455_source_table.tsv'));samples<-c('C1','C2','C3','T1','T2','T3')
counts<-as.matrix(d[,paste0('count.',samples),with=FALSE]);rownames(counts)<-d$gene_id;colnames(counts)<-samples
stopifnot(!anyDuplicated(rownames(counts)), all(is.finite(counts)),all(counts>=0),all(counts==round(counts)))
md<-data.table(sample_id=samples,GSM=paste0('GSM',9039453:9039458),group=rep(c('Control','Crizotinib'),each=3),species='Mus musculus',strain='ICR',sex='Male',tissue='liver',dose_mg_kg=c(rep(0,3),rep(300,3)),days=7,administration='oral; 7 consecutive days',group_source='GEO GSM + supplied count columns',regimen_source='PMID40685759 abstract; GEO300mg/kg sequencing design')
fwrite(md,file.path(out,'mouse_sample_metadata_frozen.tsv'),sep='\t')
group<-factor(md$group,levels=c('Control','Crizotinib'));design<-model.matrix(~group)
y0<-DGEList(counts=counts,genes=d[,.(gene_id,gene_name,EntrezID,Description)])
keep<-filterByExpr(y0,design=design);y<-calcNormFactors(y0[keep,,keep.lib.sizes=FALSE],method='TMM')
y<-estimateDisp(y,design,robust=TRUE);fit<-glmQLFit(y,design,robust=TRUE);test<-glmQLFTest(fit,coef=2)
tt<-as.data.table(topTags(test,n=Inf,sort.by='none')$table);tt[,tested:=TRUE]
allgenes<-merge(d[,.(gene_id,gene_name,EntrezID,Description)],tt[,!c('gene_name','EntrezID','Description'),with=FALSE],by='gene_id',all.x=TRUE,sort=FALSE)
allgenes[is.na(tested),tested:=FALSE];fwrite(allgenes,file.path(out,'mouse_gene_DE_full.tsv'),sep='\t')
lcpm<-cpm(y,log=TRUE,prior.count=2);fwrite(data.table(gene_id=rownames(lcpm),lcpm),file.path(out,'mouse_logCPM.tsv'),sep='\t')
fwrite(data.table(sample_id=samples,raw_library=colSums(counts),filtered_library=y$samples$lib.size,TMM=y$samples$norm.factors,genes_expressed=colSums(counts>0)),file.path(out,'mouse_library_QC.tsv'),sep='\t')
pc<-prcomp(t(lcpm),scale.=FALSE);pca<-data.table(sample_id=samples,PC1=pc$x[,1],PC2=pc$x[,2],PC3=pc$x[,3]);fwrite(pca,file.path(out,'mouse_PCA_coordinates.tsv'),sep='\t')
fwrite(data.table(sample_id=samples,cor(lcpm)),file.path(out,'mouse_sample_correlations.tsv'),sep='\t')
ann<-fread(file.path(inp,'GSE299455_reactome_source_entries.tsv'))
ann[,pathway_id:=sub('^R_MMU_([0-9]+).*','R-MMU-\\1',annotation)]
ann[,pathway_name:=gsub('_',' ',sub('^R_MMU_[0-9]+\\((.*)\\)$','\\1',annotation))]
ann<-unique(ann[grepl('^R-MMU-',pathway_id),.(gene_id,gene_name,pathway_id,pathway_name)])
fwrite(ann,file.path(out,'mouse_pathway_gene_membership.tsv'),sep='\t')
catg<-ann[,.(pathway_name=first(pathway_name),defined=uniqueN(gene_id),measured=uniqueN(gene_id[gene_id%in%rownames(lcpm)])),by=pathway_id]
catg[,coverage:=measured/defined];catg[,testable:=measured>=15&measured<=500&coverage>=.5]
fwrite(catg,file.path(out,'mouse_pathway_coverage.tsv'),sep='\t')
idx<-setNames(lapply(catg[testable==TRUE,pathway_id],function(p)which(rownames(lcpm)%in%ann[pathway_id==p,gene_id])),catg[testable==TRUE,pathway_id])
v<-voom(y,design,plot=FALSE)
cam<-camera(v,index=idx,design=design,contrast=2,inter.gene.cor=.01,sort=FALSE)
cam<-merge(data.table(pathway_id=rownames(cam),cam),catg,by='pathway_id')
cam[,lipid_keyword:=grepl('lipid|cholesterol|lipoprotein|fatty acid|triglycer|triacyl|bile acid|steroid|sphingo|phospholipid|glycerol',pathway_name,ignore.case=TRUE)]
fwrite(cam[order(FDR)],file.path(out,'mouse_Reactome_CAMERA_full.tsv'),sep='\t')
fwrite(cam[lipid_keyword==TRUE][order(FDR)],file.path(out,'mouse_lipid_pathway_view.tsv'),sep='\t')
z<-(lcpm-rowMeans(lcpm))/apply(lcpm,1,sd);z[!is.finite(z)]<-0
ps<-t(vapply(idx,function(ii)colMeans(z[ii,,drop=FALSE]),numeric(6)));colnames(ps)<-samples
fwrite(data.table(pathway_id=rownames(ps),ps),file.path(out,'mouse_pathway_scores.tsv'),sep='\t')
saveRDS(list(y=y,design=design,fit=fit,test=test,voom=v,camera=cam,metadata=md),file.path(out,'mouse_analysis_objects.rds'))
summary<-list(input_genes=nrow(counts),tested_genes=sum(keep),FDR05=sum(tt$FDR<.05),up_FDR05=sum(tt$FDR<.05&tt$logFC>0),down_FDR05=sum(tt$FDR<.05&tt$logFC<0),pathways_tested=nrow(cam),pathways_FDR05=sum(cam$FDR<.05),lipid_pathways_tested=sum(cam$lipid_keyword),lipid_pathways_FDR05=sum(cam$lipid_keyword&cam$FDR<.05),PCA_variance=(pc$sdev^2/sum(pc$sdev^2))[1:3],count_method='edgeR TMM; filterByExpr; robust dispersion and QL; two-group model; BH across all tested genes',pathway_method='voom CAMERA competitive test; fixed inter-gene correlation0.01; >=15 and <=500 measured; >=50% source coverage; BH across all tested pathways',pathway_source='Mouse Reactome annotation supplied in original GEO XLSX; no human capitalization mapping')
write_json(summary,file.path(out,'mouse_summary.json'),auto_unbox=TRUE,pretty=TRUE)
writeLines(capture.output(sessionInfo()),file.path(out,'R_sessionInfo.txt'))
print(summary);print(cam[lipid_keyword==TRUE][order(FDR)][1:min(15,.N),.(pathway_name,Direction,FDR,NGenes)])
