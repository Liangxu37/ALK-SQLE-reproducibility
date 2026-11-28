#!/usr/bin/env Rscript
root<-normalizePath(Sys.getenv('REPRO_PROJECT'),mustWork=TRUE)
.libPaths(c(file.path(root,'R_library'),.libPaths()))
suppressPackageStartupMessages({library(data.table);library(limma);library(jsonlite);library(fgsea)})
args<-commandArgs(trailingOnly=TRUE);dataset<-if(length(args))args[1] else 'acute';do_fgsea<-!(length(args)>1&&args[2]=='camera_only')
inp<-file.path(root,'inputs/analysis_v4/lorlatinib_tumor');out<-file.path(root,'results/analysis_v4/lorlatinib_tumor',dataset)
dir.create(out,recursive=TRUE,showWarnings=FALSE);dir.create(file.path(out,'gene_effects'),showWarnings=FALSE)
dir.create(file.path(root,'logs/analysis_v4'),recursive=TRUE,showWarnings=FALSE)
lc<-file(file.path(root,'logs/analysis_v4',paste0('lorlatinib_tumor_',dataset,'.log')),'wt');sink(lc,split=TRUE)
cat('Start',as.character(Sys.time()),'\n')
pi<-file.path(root,'inputs/analysis_v3/pathway_regulation');pw<-fromJSON(file.path(pi,'frozen_reactome_hgnc.json'),simplifyVector=FALSE)$pathways
catab<-rbindlist(lapply(pw,function(x)data.table(pathway=x$id,name=x$name,defined=length(x$genes),annotation_eligible=x$annotation_eligible)))
pathways<-setNames(lapply(pw,function(x)unlist(x$genes)),vapply(pw,function(x)x$id,character(1)))
pathways<-pathways[catab[annotation_eligible==TRUE,pathway]];family_n<-length(pathways)
hier<-fread(file.path(pi,'ReactomePathwaysRelation.txt'),header=FALSE,col.names=c('parent','child'))
lipids<-'R-HSA-556833';repeat{z<-union(lipids,hier[parent%in%lipids,child]);if(length(z)==length(lipids))break;lipids<-z}
catab[,lipid_metabolism_descendant:=pathway%in%lipids];fwrite(catab,file.path(out,'reactome_catalog.tsv'),sep='\t')
if(dataset=='acute') {
 env<-new.env();load(file.path(inp,'NSCLC_RRM2/data/NSCLCL_data.RData'),envir=env)
 cat('Author RData objects',paste(ls(env),collapse=', '),'\n');cat('Normalized expression dimensions',dim(env$normalized_counts),'\n');print(head(env$sample_info))
 xraw<-as.matrix(env$normalized_counts);storage.mode(xraw)<-'double';md<-fread(file.path(inp,'E-MTAB-11342_sample_metadata.tsv'))
 stopifnot(all(md$sample_id%in%colnames(xraw)),!anyDuplicated(rownames(xraw)),all(is.finite(xraw)),min(xraw)>=0)
 xraw<-xraw[,md$sample_id,drop=FALSE];stopifnot(ncol(xraw)==90,nrow(md)==90)
 fwrite(data.table(gene_symbol=rownames(xraw),xraw),file.path(out,'author_normalized_counts.tsv.gz'),sep='\t',compress='gzip')
 # Map the author's 2022 symbols to the project-frozen HGNC identifiers.
 # Exact approved symbol > unique previous symbol > unique alias. Keep unknown
 # features in the gene-test universe with an explicit prefix (no pathway match).
 hg<-fread(file.path(root,'inputs/analysis_v1/canonical/hgnc_complete_set.txt'));hg<-hg[status=='Approved']
 mkmap<-function(col){z<-rbindlist(lapply(seq_len(nrow(hg)),function(i){a<-strsplit(ifelse(is.na(hg[[col]][i]),'',hg[[col]][i]),'|',fixed=TRUE)[[1]];if(length(a))data.table(alias=a,symbol=hg$symbol[i]) else NULL}));z<-unique(z[!is.na(alias)&alias!='']);z<-z[,.(target=if(uniqueN(symbol)==1)symbol[1] else NA_character_),by=alias];setNames(z$target,z$alias)}
 previous<-mkmap('prev_symbol');aliases<-mkmap('alias_symbol');raw_symbols<-rownames(xraw)
 resolved<-ifelse(raw_symbols%in%hg$symbol,raw_symbols,unname(previous[raw_symbols]));ix<-is.na(resolved);resolved[ix]<-unname(aliases[raw_symbols[ix]])
 amap<-data.table(source_gene_symbol=raw_symbols,approved_symbol=resolved,analysis_symbol=ifelse(is.na(resolved),paste0('UNMAPPED__',raw_symbols),resolved),mean_normalized=rowMeans(xraw))
 setorder(amap,analysis_symbol,-mean_normalized,source_gene_symbol);amap[,kept:=!duplicated(analysis_symbol)]
 fwrite(amap,file.path(out,'HGNC_mapping_audit.tsv'),sep='\t');sel<-amap[kept==TRUE];xraw<-xraw[sel$source_gene_symbol,,drop=FALSE];rownames(xraw)<-sel$analysis_symbol
 fmap<-setNames(sel$analysis_symbol,sel$source_gene_symbol)
 fwrite(data.table(gene_symbol=rownames(xraw),xraw),file.path(out,'analysis_normalized_counts.tsv.gz'),sep='\t',compress='gzip')
 cat('HGNC mapping: author',length(raw_symbols),'analysis',nrow(xraw),'unresolved',sum(is.na(sel$approved_symbol)),'\n')
 if(exists('res_diff_expr',envir=env)) {
  original<-rbindlist(lapply(names(env$res_diff_expr),function(n){z<-as.data.table(env$res_diff_expr[[n]]);z[,author_contrast:=n];z}),fill=TRUE)
  fwrite(original,file.path(out,'author_DESeq2_full_results.tsv.gz'),sep='\t',compress='gzip')
 }
} else {
 md<-fread(file.path(inp,'GSE188406_sample_metadata.tsv'));a<-fread(cmd=paste('gzip -dc',shQuote(file.path(inp,'GSE188406_gene_log2_SSTRMA.tsv.gz'))));xraw<-as.matrix(a[,-1]);rownames(xraw)<-a$gene_symbol;storage.mode(xraw)<-'double'
 xraw<-xraw[,md$sample_id,drop=FALSE]
}
fwrite(md,file.path(out,'sample_metadata.tsv'),sep='\t');fwrite(md[,.N,by=.(cell_line,duration_h,treatment)],file.path(out,'sample_counts.tsv'),sep='\t')
allgene<-allcam<-allgsea<-allqc<-allagree<-models<-list();k<-0
for(cl in unique(md$cell_line))for(tm in sort(unique(md[cell_line==cl,duration_h]))) {
 sm<-md[cell_line==cl&duration_h==tm];nrm<-xraw[,sm$sample_id,drop=FALSE]
 keep<-if(dataset=='acute')rowSums(nrm>=10)>=3 else rep(TRUE,nrow(nrm))
 x<-if(dataset=='acute')log2(nrm[keep,,drop=FALSE]+1) else nrm[keep,,drop=FALSE]
 sm[,treatment:=factor(treatment,levels=intersect(c('Control','Alectinib','Brigatinib','Lorlatinib'),as.character(treatment)))]
 design<-model.matrix(~0+treatment,as.data.frame(sm));colnames(design)<-levels(sm$treatment);rownames(design)<-sm$sample_id
 stopifnot(qr(design)$rank==ncol(design),all(table(sm$treatment)==3),all(is.finite(x)))
 pcs<-prcomp(t(x),center=TRUE,scale.=FALSE);pv<-pcs$sdev^2/sum(pcs$sdev^2)
 fwrite(cbind(sm,data.table(PC1=pcs$x[,1],PC2=pcs$x[,2],PC1_variance=pv[1],PC2_variance=pv[2])),file.path(out,paste0(cl,'_',tm,'h_PCA.tsv')),sep='\t')
 cn<-c('Lorlatinib-Control','Alectinib-Control','Brigatinib-Control','Lorlatinib-Alectinib','Lorlatinib-Brigatinib')
 cn<-cn[vapply(strsplit(cn,'-'),function(z)all(z%in%colnames(design)),logical(1))];C<-makeContrasts(contrasts=cn,levels=design)
 fit0<-lmFit(x,design);fit<-eBayes(contrasts.fit(fit0,C),trend=TRUE,robust=TRUE)
 coverage<-rbindlist(lapply(names(pathways),function(pid){ng<-length(intersect(pathways[[pid]],rownames(x)));data.table(pathway=pid,defined=length(pathways[[pid]]),measured=ng,coverage=ng/length(pathways[[pid]]),testable=ng>=15&&ng/length(pathways[[pid]])>=.5)}))
 index<-lapply(pathways[coverage[testable==TRUE,pathway]],function(g)which(rownames(x)%in%g))
 for(ci in seq_along(cn)) {
  k<-k+1;contrast<-gsub('-','_vs_',cn[ci],fixed=TRUE);model<-paste(dataset,cl,paste0(tm,'h'),contrast,sep='__');cat('MODEL',model,'genes',nrow(x),'pathways',length(index),'\n');flush.console()
  tt<-as.data.table(topTable(fit,coef=ci,number=Inf,sort.by='none',confint=TRUE),keep.rownames='gene_symbol')
  setnames(tt,c('logFC','P.Value','adj.P.Val','CI.L','CI.R'),c('effect','p_value','genomewide_BH','ci_low','ci_high'))
  tt[,`:=`(model=model,cell_line=cl,duration_h=tm,contrast=contrast,se=fit$stdev.unscaled[,ci]*sqrt(fit$s2.post),df=fit$df.total)]
  # Validate every coefficient using unmoderated group means, independent of limma.
  parts<-strsplit(cn[ci],'-',fixed=TRUE)[[1]];manual<-rowMeans(x[,sm$treatment==parts[1],drop=FALSE])-rowMeans(x[,sm$treatment==parts[2],drop=FALSE]);err<-max(abs(manual-tt$effect));stopifnot(err<1e-10)
  allqc[[model]]<-data.table(model=model,n_samples=ncol(x),n_genes=nrow(x),design_rank=qr(design)$rank,residual_df=nrow(design)-ncol(design),ols_max_abs_error=err,n_DE_FDR05=sum(tt$genomewide_BH<.05),n_up_FDR05=sum(tt$genomewide_BH<.05&tt$effect>0),n_down_FDR05=sum(tt$genomewide_BH<.05&tt$effect<0))
  fwrite(tt,file.path(out,'gene_effects',paste0(model,'.tsv.gz')),sep='\t',compress='gzip');allgene[[model]]<-tt
  ca<-as.data.table(camera(x,index,design=design,contrast=C[,ci],inter.gene.cor=.01,trend.var=TRUE,sort=FALSE),keep.rownames='pathway')
  setnames(ca,c('PValue','FDR'),c('p_value','internal_BH'));ca<-merge(coverage,ca,by='pathway',all.x=TRUE,sort=FALSE)
  ca[,`:=`(model=model,cell_line=cl,duration_h=tm,contrast=contrast,within_model_BH=p.adjust(p_value,'BH',n=family_n))]
  ca<-merge(ca,catab[,.(pathway,name,lipid_metabolism_descendant)],by='pathway',all.x=TRUE);allcam[[model]]<-ca
  fwrite(ca,file.path(out,paste0(model,'_CAMERA.tsv')),sep='\t')
  models[[model]]<-list(expression=x,metadata=sm,design=design,contrast=C[,ci],limma_effects=tt,scale=if(dataset=='acute')'log2(author DESeq2 normalized counts + 1)' else 'log2 SST-RMA')
  if(dataset=='acute'&&parts[2]=='Control') {
   oldname<-paste0(cl,'.',tm,'h_',parts[1]);old<-as.data.table(env$res_diff_expr[[oldname]]);old<-old[HGNC%in%names(fmap)];old[,HGNC:=unname(fmap[HGNC])]
   if(nrow(old)) {a<-merge(tt[,.(gene_symbol,effect,genomewide_BH)],old[,.(gene_symbol=HGNC,author_lfc=log2FoldChange,author_p=pvalue,author_BH=padj)],by='gene_symbol');allagree[[model]]<-data.table(model=model,n_matched=nrow(a),pearson_lfc=cor(a$effect,a$author_lfc,use='complete.obs'),spearman_lfc=cor(a$effect,a$author_lfc,method='spearman',use='complete.obs'),same_sign=mean(sign(a$effect)==sign(a$author_lfc),na.rm=TRUE));fwrite(a,file.path(out,paste0(model,'_author_agreement.tsv.gz')),sep='\t',compress='gzip')}
  }
  if(do_fgsea) {
   rr<-tt[is.finite(t)][order(-t,gene_symbol)];ranks<-setNames(rr$t,rr$gene_symbol);set.seed(20261103+k)
   fg<-as.data.table(fgseaMultilevel(pathways=pathways[names(index)],stats=ranks,minSize=15,maxSize=500,eps=1e-8,sampleSize=101,nPermSimple=1000,nproc=2))
   fg[,leading_edge:=vapply(leadingEdge,paste,collapse=';',character(1))];fg[,leadingEdge:=NULL];setnames(fg,c('pval','padj'),c('p_value','internal_BH'))
   fg<-merge(coverage,fg,by='pathway',all.x=TRUE,sort=FALSE);fg[,`:=`(model=model,cell_line=cl,duration_h=tm,contrast=contrast,within_model_BH=p.adjust(p_value,'BH',n=family_n))]
   fg<-merge(fg,catab[,.(pathway,name,lipid_metabolism_descendant)],by='pathway',all.x=TRUE);allgsea[[model]]<-fg
   fwrite(fg,file.path(out,paste0(model,'_fgsea.tsv')),sep='\t')
  }
 }
 # Incremental model files allow independent checks while other strata run.
 saveRDS(models,file.path(out,'model_objects.rds'),compress=FALSE)
}
ge<-rbindlist(allgene);ge[,all_contrasts_BH:=p.adjust(p_value,'BH')];fwrite(ge,file.path(out,'all_gene_effects.tsv.gz'),sep='\t',compress='gzip')
ca<-rbindlist(allcam);ca[,all_contrasts_BH:=p.adjust(p_value,'BH',n=family_n*length(allcam))];fwrite(ca,file.path(out,'all_CAMERA.tsv'),sep='\t');fwrite(ca[lipid_metabolism_descendant==TRUE],file.path(out,'lipid_family_CAMERA.tsv'),sep='\t')
if(length(allgsea)) {fg<-rbindlist(allgsea);fg[,all_contrasts_BH:=p.adjust(p_value,'BH',n=family_n*length(allgsea))];fwrite(fg,file.path(out,'all_fgsea.tsv'),sep='\t');fwrite(fg[lipid_metabolism_descendant==TRUE],file.path(out,'lipid_family_fgsea.tsv'),sep='\t')}
fwrite(rbindlist(allqc),file.path(out,'model_qc.tsv'),sep='\t');if(length(allagree))fwrite(rbindlist(allagree),file.path(out,'author_DESeq2_agreement.tsv'),sep='\t')
capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))
cat('Completed',as.character(Sys.time()),'models',length(allgene),'\n');sink();close(lc)
