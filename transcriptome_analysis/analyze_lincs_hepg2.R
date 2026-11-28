root <- normalizePath(Sys.getenv('REPRO_PROJECT'));.libPaths(c(file.path(root,'R_library'),.libPaths()))
source(file.path(root, 'scripts', 'camera_ranked.R'))
suppressPackageStartupMessages({library(data.table);library(limma);library(jsonlite)});setDTthreads(2)
I<-file.path(root,'inputs/analysis_v8/hepatic');O<-file.path(root,'results/analysis_v8/hepatic');P<-file.path(root,'inputs/analysis_v3/pathway_regulation')
d<-fread(file.path(I,'LINCS_HEPG2_level5_matrix.tsv'));gi<-fread(file.path(I,'geneinfo_beta.txt'));md<-fread(file.path(I,'LINCS_HEPG2_metadata_matched.tsv'))
md[,dose_uM:=as.numeric(sub(' .*','',pert_idose))];md[,time_h:=as.numeric(sub(' .*','',pert_itime))];md[,project:=sub('_.*','',sig_id)];md[,drug:=pert_iname]
md[,original_distil_count:=lengths(strsplit(distil_id,'|',fixed=TRUE))];md[,assay:='LINCS2020 Level5 aggregate differential z scores'];md[,metadata_source:='Exact signature-ID match to original GSE92742/GSE70138 sig_info']
md<-md[match(names(d)[-1],sig_id)];stopifnot(!anyNA(md$sig_id),all(md$cell_id=='HEPG2'),all(is.finite(md$dose_uM)))
fwrite(md,file.path(O,'LINCS_HEPG2_conditions_frozen.tsv'),sep='\t')
a<-merge(d[,.(gene_id)],gi,by='gene_id',all.x=TRUE,sort=FALSE);a<-a[match(d$gene_id,gene_id)];stopifnot(!anyNA(a$gene_symbol))
x<-as.matrix(d[,-1]);rownames(x)<-a$gene_symbol;stopifnot(all(is.finite(x)))
a[,feature_priority:=match(feature_space,c('landmark','best inferred','inferred'))];a[,row_original:=seq_len(.N)];ord<-a[order(gene_symbol,feature_priority,gene_id)];keep<-ord[!duplicated(gene_symbol),row_original];a[,retained_symbol_analysis:=row_original%in%keep]
fwrite(data.table(a,x),file.path(O,'LINCS_HEPG2_gene_z_full.tsv'),sep='\t');fwrite(a[retained_symbol_analysis==FALSE],file.path(O,'LINCS_HEPG2_duplicate_symbol_resolution.tsv'),sep='\t')
a<-a[keep];x<-x[keep,,drop=FALSE];stopifnot(!anyDuplicated(rownames(x)))
qc<-data.table(sig_id=colnames(x),n_genes=nrow(x),landmark_genes=sum(a$feature_space=='landmark'),inferred_genes=sum(a$feature_space!='landmark'),z_mean=colMeans(x),z_sd=apply(x,2,sd),n_abs_z_gt2=colSums(abs(x)>2));fwrite(qc,file.path(O,'LINCS_HEPG2_signature_QC.tsv'),sep='\t')
pw<-fromJSON(file.path(P,'frozen_reactome_hgnc.json'),simplifyVector=FALSE)$pathways;pw<-Filter(function(p)isTRUE(p$annotation_eligible),pw)
ps<-setNames(lapply(pw,function(p)unlist(p$genes)),vapply(pw,function(p)p$id,character(1)))
catg<-rbindlist(lapply(pw,function(p){g<-unlist(p$genes);n<-sum(g%in%rownames(x));data.table(pathway=p$id,name=p$name,defined=length(g),measured=n,landmark=sum(g%in%a[feature_space=='landmark',gene_symbol]),inferred=sum(g%in%a[feature_space!='landmark',gene_symbol]),coverage=n/length(g))}))
catg[,testable:=measured>=15&coverage>=.5];idx<-lapply(ps[catg[testable==TRUE,pathway]],function(g)which(rownames(x)%in%g))
rr<-rbindlist(lapply(seq_len(ncol(x)),function(j){c<-camera_ranked(x[,j], idx);r<-data.table(pathway=rownames(c),c);r[,sig_id:=colnames(x)[j]];r[,mean_z:=vapply(idx,function(ii)mean(x[ii,j]),numeric(1))];r[,median_z:=vapply(idx,function(ii)median(x[ii,j]),numeric(1))];r}))
rr[,FDR_all_profiles:=p.adjust(PValue,'BH')];rr<-merge(merge(rr,catg,by='pathway'),md[,.(sig_id,drug,dose_uM,time_h,project)],by='sig_id')
fwrite(rr,file.path(O,'LINCS_HEPG2_Reactome_CAMERA_full.tsv'),sep='\t');fwrite(catg,file.path(O,'LINCS_HEPG2_pathway_coverage.tsv'),sep='\t')
net<-fread(file.path(P,'collectri_signed_approved.tsv'));tc<-net[,.(defined=.N,measured=sum(target%in%rownames(x)),landmark=sum(target%in%a[feature_space=='landmark',gene_symbol])),by=source];tc[,coverage:=measured/defined];tc[,testable:=measured>=15&coverage>=.5]
tr<-rbindlist(lapply(tc[testable==TRUE,source],function(tf){q<-net[source==tf&target%in%rownames(x)];data.table(TF=tf,sig_id=colnames(x),signed_target_z=colMeans(x[q$target,,drop=FALSE]*q$mor))}));tr<-merge(merge(tr,tc,by.x='TF',by.y='source'),md[,.(sig_id,drug,dose_uM,time_h,project)],by='sig_id')
fwrite(tr,file.path(O,'LINCS_HEPG2_TF_signed_target_z_full.tsv'),sep='\t');fwrite(tc,file.path(O,'LINCS_HEPG2_TF_coverage.tsv'),sep='\t')
mouse<-fread(file.path(O,'mouse_human_harmonized_Reactome_CAMERA.tsv'));co<-merge(rr,mouse[,.(pathway,mouse_direction=Direction,mouse_P=PValue,mouse_FDR=FDR)],by='pathway')
co[,mouse_signed_logP:=ifelse(mouse_direction=='Up',1,-1)*(-log10(mouse_P))];co[,HEPG2_signed_logP:=ifelse(Direction=='Up',1,-1)*(-log10(PValue))];co[,concordant:=Direction==mouse_direction]
cs<-co[,.(shared_pathways=.N,spearman_signed_logP=cor(mouse_signed_logP,HEPG2_signed_logP,method='spearman'),same_direction_fraction=mean(concordant),mouse_FDR05=sum(mouse_FDR<.05),mouse_FDR05_concordance=mean(concordant[mouse_FDR<.05])),by=.(sig_id,drug,dose_uM,time_h,project)]
fwrite(co,file.path(O,'mouse_HEPG2_pathway_concordance_full.tsv'),sep='\t');fwrite(cs,file.path(O,'mouse_HEPG2_pathway_concordance_summary.tsv'),sep='\t')
fv<-rr[grepl('Cholesterol biosynthesis$|Unfolded Protein Response|Respiratory electron transport$|Regulation of cholesterol biosynthesis by SREBP|Activation of gene expression by SREBF',name)];fwrite(fv,file.path(O,'LINCS_HEPG2_host_mechanism_pathway_view.tsv'),sep='\t')
summary<-list(signatures=ncol(x),genes=nrow(x),original_features=nrow(d),landmark=sum(a$feature_space=='landmark'),inferred=sum(a$feature_space!='landmark'),best_inferred=sum(a$feature_space=='best inferred'),other_inferred=sum(a$feature_space=='inferred'),drugs=unique(md$drug),times_h=unique(md$time_h),pathways_tested=nrow(catg[testable==TRUE]),TF_scores=nrow(tc[testable==TRUE]),test='CAMERA pre-ranked, rank transformation, fixed intergene correlation 0.01; BH within profile and additionally all profiles',statistical_unit='Each Level5 signature is an aggregated condition; doses/project batches are separately reported',TF_definition='Descriptive mean of target z multiplied by CollecTRI signed edge; no replicate-level TF p value',duplicate_gene_symbol_rule='One MIA2 duplicate resolved by landmark > best inferred > inferred, then numerical gene-ID order; all original features retained in full source table')
write_json(summary,file.path(O,'LINCS_HEPG2_analysis_summary.json'),auto_unbox=TRUE,pretty=TRUE);print(summary);print(fv[name=='Cholesterol biosynthesis',.(drug,dose_uM,time_h,project,Direction,FDR,FDR_all_profiles,mean_z)][order(drug,project,dose_uM)])
