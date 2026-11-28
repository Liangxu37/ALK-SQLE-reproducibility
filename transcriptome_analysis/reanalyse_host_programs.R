root <- normalizePath(Sys.getenv('REPRO_PROJECT'))
source(file.path(root, 'scripts', 'camera_ranked.R'))
task <- file.path(root,'work/20261114_药物模型机制重分析')
out <- file.path(task,'host_programs'); dir.create(out,recursive=TRUE,showWarnings=FALSE)
.libPaths(c(file.path(root,'R_library'),.libPaths()))
suppressPackageStartupMessages({library(data.table);library(limma);library(jsonlite)})
setDTthreads(3);set.seed(20261114)
old <- file.path(root,'results/analysis_v8/hepatic')
lib <- file.path(root,'inputs/analysis_v3/pathway_regulation')
meta_file <- file.path(root,'work/20261111_MYLIP_FDA筛选/metadata_correction/Figure3/source_data/HEPG2_all18_condition_metadata_corrected.tsv')
md <- fread(meta_file)
stopifnot(nrow(md)==18,uniqueN(md$sig_id)==18,sum(md$qc_pass==1)==16)
write_t <- function(x,name) fwrite(x,file.path(out,name),sep='\t',na='NA')
md[,primary_host_eligible:=qc_pass==1 & drug=='crizotinib' & time_h==24]
md[,multi_instance_support:=primary_host_eligible & native_2020_nsample>=2]
write_t(md,'condition_metadata_corrected.tsv')

# Frozen whole-library annotations, classified after full-background tests.
allpw <- fromJSON(file.path(lib,'frozen_reactome_hgnc.json'),simplifyVector=FALSE)$pathways
pw <- Filter(function(x)isTRUE(x$annotation_eligible),allpw)
sets <- setNames(lapply(pw,function(x)unlist(x$genes)),vapply(pw,function(x)x$id,character(1)))
catalog <- rbindlist(lapply(pw,function(x)data.table(pathway=x$id,name=x$name,defined=length(unlist(x$genes)))))
roots <- vapply(Filter(function(x)tolower(x$name)=='metabolism of lipids',allpw),function(x)x$id,character(1))
rels <- fread(file.path(lib,'ReactomePathwaysRelation.txt'),header=FALSE,col.names=c('parent','child'))
branch <- roots
repeat {nxt<-unique(c(branch,rels[parent%in%branch,child]));if(length(nxt)==length(branch))break;branch<-nxt}
kw <- 'lipid|cholesterol|lipoprotein|fatty acid|triglyceride|triacylglycer|bile acid|steroid|sterol|sphingo|phospholipid|glycerol'
catalog[,lipid_branch:=pathway%in%branch]
catalog[,lipid_keyword:=grepl(kw,name,ignore.case=TRUE)]
catalog[,lipid_label:=lipid_branch|lipid_keyword]
write_t(catalog,'Reactome_annotation_catalog_all_eligible.tsv')

strata <- list(
 crizotinib_24h_QC=md[primary_host_eligible==TRUE,sig_id],
 crizotinib_24h_QC_multi=md[multi_instance_support==TRUE,sig_id],
 crizotinib_6h_QC=md[qc_pass==1 & drug=='crizotinib' & time_h==6,sig_id],
 alectinib_24h_QC=md[qc_pass==1 & drug=='alectinib' & time_h==24,sig_id])
stopifnot(identical(lengths(strata),c(crizotinib_24h_QC=9L,crizotinib_24h_QC_multi=5L,crizotinib_6h_QC=1L,alectinib_24h_QC=6L)))
membership <- rbindlist(lapply(names(strata),function(s)data.table(stratum=s,sig_id=strata[[s]])))
membership <- merge(membership,md,by='sig_id',sort=FALSE)
write_t(membership,'analysis_stratum_membership.tsv')

# Whole-gene single-condition CAMERA values remain unchanged. BH family is drug/time/QC stratum.
base <- fread(file.path(old,'LINCS_HEPG2_Reactome_CAMERA_full.tsv'))
base <- base[,.(sig_id,pathway,NGenes,Direction,PValue,FDR_original_profile=FDR,
                FDR_original_all_profiles=FDR_all_profiles,mean_z,median_z)]
base <- merge(base,catalog,by='pathway')
profile <- merge(base,membership,by='sig_id',allow.cartesian=TRUE)
profile[,FDR_family:=p.adjust(PValue,'BH'),by=stratum]
profile[,test_family_n:=.N,by=stratum]
profile[,condition_rank_all_programs:=frank(PValue,ties.method='min'),by=.(stratum,sig_id)]
profile[,measurement_space:='all_symbol_measured_and_inferred']
write_t(profile,'Reactome_all_gene_condition_tests_QC_strata.tsv')

# Descriptive aggregation across dose conditions, with project as the reporting unit.
project_program <- function(x){
 x[,.(n_conditions=.N,min_dose_uM=min(dose_uM),max_dose_uM=max(dose_uM),
       median_mean_z=median(mean_z),median_gene_median_z=median(median_z),
       median_condition_program_rank=as.numeric(median(condition_rank_all_programs)),
       n_camera_up=sum(Direction=='Up'),n_camera_down=sum(Direction=='Down'),
       n_family_FDR05=sum(FDR_family<.05),
       n_family_FDR05_up=sum(FDR_family<.05 & Direction=='Up'),
       n_family_FDR05_down=sum(FDR_family<.05 & Direction=='Down'),
       min_condition_P=min(PValue),min_condition_family_FDR=min(FDR_family),
       native_nsample_min=min(native_2020_nsample),native_nsample_max=max(native_2020_nsample)),
   by=.(stratum,drug,time_h,project,pathway,name,lipid_branch,lipid_keyword,lipid_label)]
}
pp <- project_program(profile)
pp[,project_direction:=fifelse(median_mean_z>0,'Up',fifelse(median_mean_z<0,'Down','Zero'))]
pp[,n_family_FDR05_consistent_with_project_direction:=fifelse(project_direction=='Up',n_family_FDR05_up,fifelse(project_direction=='Down',n_family_FDR05_down,0L))]
write_t(pp,'Reactome_all_gene_project_summaries.tsv')
consensus_program <- function(pp){
 pp[,.(n_projects=.N,n_projects_up=sum(project_direction=='Up'),n_projects_down=sum(project_direction=='Down'),
        median_project_mean_z=median(median_mean_z),min_project_mean_z=min(median_mean_z),max_project_mean_z=max(median_mean_z),
        median_project_condition_rank=median(median_condition_program_rank),
        all_projects_same_direction=uniqueN(project_direction)==1 & all(project_direction!='Zero'),
        n_projects_with_family_FDR05=sum(n_family_FDR05>0),
        n_projects_with_direction_consistent_family_FDR05=sum(n_family_FDR05_consistent_with_project_direction>0),
        n_conditions=sum(n_conditions),n_significant_conditions=sum(n_family_FDR05)),
    by=.(stratum,drug,time_h,pathway,name,lipid_branch,lipid_keyword,lipid_label)]
}
cp <- consensus_program(pp)
mouse <- fread(file.path(old,'mouse_human_harmonized_Reactome_CAMERA.tsv'))[,.(pathway,mouse_Direction=Direction,mouse_P=PValue,mouse_FDR=FDR,mouse_NGenes=NGenes)]
cp <- merge(cp,mouse,by='pathway',all.x=TRUE)
cp[,consensus_direction:=fifelse(median_project_mean_z>0,'Up',fifelse(median_project_mean_z<0,'Down','Zero'))]
cp[,same_direction_as_mouse:=consensus_direction==mouse_Direction]
write_t(cp,'Reactome_all_gene_consensus_and_mouse.tsv')
write_t(cp[order(stratum,median_project_condition_rank,pathway)],'Reactome_all_gene_global_program_ranks.tsv')
write_t(cp[lipid_label==TRUE],'Reactome_lipid_label_view_all_gene.tsv')

# Directly measured landmark genes: independent 978-gene background, >=10 covered genes.
g <- fread(file.path(old,'LINCS_HEPG2_gene_z_full.tsv'))
g <- g[retained_symbol_analysis==TRUE]
stopifnot(nrow(g)==12327,uniqueN(g$gene_symbol)==12327,sum(g$feature_space=='landmark')==978)
lm <- g[feature_space=='landmark']
x <- as.matrix(lm[,md$sig_id,with=FALSE]);rownames(x)<-lm$gene_symbol
lcat <- copy(catalog)
lcat[,landmark_measured:=vapply(pathway,function(p)sum(sets[[p]]%in%rownames(x)),integer(1))]
lcat[,landmark_coverage:=landmark_measured/defined]
lcat[,landmark_testable:=landmark_measured>=10]
write_t(lcat,'Reactome_landmark_coverage_all_eligible.tsv')
indices <- lapply(sets[lcat[landmark_testable==TRUE,pathway]],function(ids)which(rownames(x)%in%ids))
lm_condition <- rbindlist(lapply(md[qc_pass==1,sig_id],function(s){
 c<-camera_ranked(x[,s], indices)
 z<-data.table(pathway=rownames(c),c)
 z[,PValue_raw_camera:=PValue]
 z[,PValue:=pmin(1,pmax(0,PValue_raw_camera))]
 z[,sig_id:=s]
 z[,mean_z:=vapply(indices,function(ii)mean(x[ii,s]),numeric(1))]
 z[,median_z:=vapply(indices,function(ii)median(x[ii,s]),numeric(1))]
 z
}))
lm_condition <- merge(lm_condition,lcat,by='pathway')
lm_profiles <- merge(lm_condition,membership,by='sig_id',allow.cartesian=TRUE)
lm_profiles[,FDR_family:=p.adjust(PValue,'BH'),by=stratum]
lm_profiles[,test_family_n:=.N,by=stratum]
lm_profiles[,condition_rank_all_programs:=frank(PValue,ties.method='min'),by=.(stratum,sig_id)]
lm_profiles[,measurement_space:='landmark_measured']
write_t(lm_profiles,'Reactome_landmark_condition_tests_QC_strata.tsv')
lm_pp <- project_program(lm_profiles)
lm_pp[,project_direction:=fifelse(median_mean_z>0,'Up',fifelse(median_mean_z<0,'Down','Zero'))]
lm_pp[,n_family_FDR05_consistent_with_project_direction:=fifelse(project_direction=='Up',n_family_FDR05_up,fifelse(project_direction=='Down',n_family_FDR05_down,0L))]
write_t(lm_pp,'Reactome_landmark_project_summaries.tsv')
lm_cp<-consensus_program(lm_pp)
lm_cp<-merge(lm_cp,mouse,by='pathway',all.x=TRUE)
write_t(lm_cp,'Reactome_landmark_consensus_and_mouse.tsv')
write_t(lm_cp[lipid_label==TRUE],'Reactome_lipid_label_view_landmark.tsv')

# Whole-gene project summaries, no P values across dose/profile aggregates.
gene_long <- melt(g[,c('gene_symbol','feature_space',md$sig_id),with=FALSE],id.vars=c('gene_symbol','feature_space'),variable.name='sig_id',value.name='z')
gene_long[,sig_id:=as.character(sig_id)]
gene_long <- merge(gene_long,membership[,.(sig_id,stratum,drug,time_h,project,dose_uM,native_2020_nsample)],by='sig_id',allow.cartesian=TRUE)
gp <- gene_long[,.(n_conditions=.N,median_z=median(z),min_z=min(z),max_z=max(z),
                   n_positive=sum(z>0),n_negative=sum(z<0),n_abs_z_ge2=sum(abs(z)>=2),
                   native_nsample_min=min(native_2020_nsample),native_nsample_max=max(native_2020_nsample)),
                by=.(stratum,drug,time_h,project,gene_symbol,feature_space)]
gp[,project_direction:=sign(median_z)]
write_t(gp,'gene_all_project_summaries.tsv')
write_t(gp,'gene_project_summary.tsv')
gc <- gp[,.(n_projects=.N,median_project_z=median(median_z),min_project_z=min(median_z),max_project_z=max(median_z),
             n_projects_positive=sum(project_direction>0),n_projects_negative=sum(project_direction<0),
             all_projects_same_direction=uniqueN(project_direction)==1 & all(project_direction!=0),
             n_conditions=sum(n_conditions),n_positive_conditions=sum(n_positive),n_negative_conditions=sum(n_negative)),
          by=.(stratum,drug,time_h,gene_symbol,feature_space)]
mouse_de <- fread(file.path(old,'mouse_gene_DE_full.tsv'))
mouse_map <- fread(file.path(old,'mouse_tested_gene_ortholog_map.tsv'))
mouse_gene <- merge(mouse_map[,.(gene_id,gene_symbol=human_symbol)],mouse_de[tested==TRUE,.(gene_id,mouse_symbol=gene_name,mouse_logFC=logFC,mouse_P=PValue,mouse_FDR=FDR)],by='gene_id')
setnames(mouse_gene,'gene_id','mouse_gene_id')
stopifnot(!anyDuplicated(mouse_gene$gene_symbol))
write_t(mouse_gene,'mouse_gene_baseline_selected_orthologs.tsv')
gc <- merge(gc,mouse_gene,by='gene_symbol',all.x=TRUE)
gc[,same_direction_as_mouse:=sign(median_project_z)==sign(mouse_logFC)]
write_t(gc,'gene_all_consensus_and_mouse.tsv')
write_t(gc,'gene_consensus_summary.tsv')

# Frozen memberships used by root candidate integration; includes absent/unmeasured genes.
members<-rbindlist(lapply(names(sets),function(p)data.table(pathway=p,gene_symbol=sets[[p]])))
members<-merge(members,catalog,by='pathway')
members<-merge(members,g[,.(gene_symbol,feature_space)],by='gene_symbol',all.x=TRUE)
members[,HEPG2_measured_or_inferred:=!is.na(feature_space)]
members[,direct_landmark:=!is.na(feature_space)&feature_space=='landmark']
members[,mouse_baseline_tested:=gene_symbol%in%mouse_gene$gene_symbol]
write_t(members,'Reactome_gene_membership.tsv')
write_t(members[lipid_label==TRUE],'Reactome_lipid_gene_membership.tsv')
sterol<-members[grepl('Cholesterol biosynthesis$|Regulation of cholesterol biosynthesis|Activation of gene expression by SREBF',name)&direct_landmark==TRUE,.(pathway,name,gene_symbol)]
write_t(merge(sterol,gp[feature_space=='landmark'],by='gene_symbol',allow.cartesian=TRUE),'sterol_direct_landmark_gene_project_values.tsv')

# All frozen CollecTRI footprints; HEPG2 values remain descriptive.
tf0<-fread(file.path(old,'LINCS_HEPG2_TF_signed_target_z_full.tsv'))
tf0<-tf0[,.(sig_id,TF,signed_target_z,defined,measured,landmark,coverage)]
tf<-merge(tf0,membership[,.(sig_id,stratum,drug,time_h,project,dose_uM,native_2020_nsample)],by='sig_id',allow.cartesian=TRUE)
write_t(tf,'CollecTRI_all_condition_footprints_QC_strata.tsv')
tp<-tf[,.(n_conditions=.N,median_signed_target_z=median(signed_target_z),min_signed_target_z=min(signed_target_z),max_signed_target_z=max(signed_target_z),
          n_positive=sum(signed_target_z>0),n_negative=sum(signed_target_z<0),defined=first(defined),measured=first(measured),landmark=first(landmark),coverage=first(coverage)),
       by=.(stratum,drug,time_h,project,TF)]
tp[,project_direction:=sign(median_signed_target_z)]
write_t(tp,'CollecTRI_all_project_footprints.tsv')
tc<-tp[,.(n_projects=.N,median_project_signed_target_z=median(median_signed_target_z),n_projects_positive=sum(project_direction>0),n_projects_negative=sum(project_direction<0),
          all_projects_same_direction=uniqueN(project_direction)==1 & all(project_direction!=0),landmark=first(landmark),measured=first(measured),defined=first(defined),coverage=first(coverage)),
       by=.(stratum,drug,time_h,TF)]
mtf<-fread(file.path(old,'mouse_TF_signed_footprint_full.tsv'))[,.(TF,mouse_TF_score_difference=logFC,mouse_P=P.Value,mouse_FDR=adj.P.Val)]
tc<-merge(tc,mtf,by='TF',all.x=TRUE)
tc[,same_direction_as_mouse:=sign(median_project_signed_target_z)==sign(mouse_TF_score_difference)]
write_t(tc,'CollecTRI_all_consensus_and_mouse.tsv')

# All program ranks retained; lipid labels are post-test annotations.
summary<-list(date='2026-11-14',stratum_profiles=as.list(lengths(strata)),
             measurement_spaces=list(primary='all_symbol_measured_and_inferred',landmark='landmark_measured',landmark_background_n=978,landmark_min_covered=10),
             full_gene_programs=uniqueN(base$pathway),annotation_eligible_programs=nrow(catalog),
             landmark_background=nrow(lm),landmark_testable_programs=nrow(lcat[landmark_testable==TRUE]),
             landmark_raw_P_clipped_unique_condition_tests=sum(lm_condition$PValue_raw_camera<0|lm_condition$PValue_raw_camera>1),
             lipid_branch_root=roots,lipid_labeled_eligible_programs=sum(catalog$lipid_label),
             TFs=uniqueN(tf$TF),gene_symbols=nrow(g),
             families=profile[,.(n_tests=.N,n_FDR05=sum(FDR_family<.05),n_lipid_FDR05=sum(FDR_family<.05&lipid_label)),by=stratum],
             landmark_families=lm_profiles[,.(n_tests=.N,n_FDR05=sum(FDR_family<.05),n_lipid_FDR05=sum(FDR_family<.05&lipid_label)),by=stratum],
             lipid_program_consensus=cp[,.(n_lipid_same_direction_two_projects=sum(lipid_label & n_projects>=2 & all_projects_same_direction),
                                          n_lipid_two_projects_each_significant=sum(lipid_label & n_projects>=2 & all_projects_same_direction & n_projects_with_direction_consistent_family_FDR05==n_projects)),by=stratum],
             statistical_definition='Existing condition-level whole-gene CAMERA P reused; BH within compound/time/QC stratum. Landmark CAMERA rank-based, 978-gene background, >=10 covered genes, fixed correlation0.01. Project dose medians and consensus are descriptive; no replicate P generated.',
             old_baselines_modified=FALSE,new_target_selected=FALSE,new_docking=FALSE)
write_json(summary,file.path(out,'host_program_summary.json'),pretty=TRUE,auto_unbox=TRUE,na='null')
writeLines(capture.output(sessionInfo()),file.path(out,'R_sessionInfo.txt'))
cat(toJSON(summary,auto_unbox=TRUE,pretty=TRUE),'\n')
cat('\nCholesterol coverage:\n');print(lcat[grepl('Cholesterol biosynthesis$|Metabolism of steroids|Regulation of cholesterol',name),.(pathway,name,landmark_measured,landmark_testable)])
cat('\nPrimary lipid full-gene project support:\n');print(cp[stratum=='crizotinib_24h_QC' & lipid_label==TRUE][order(-n_projects_with_family_FDR05,-abs(median_project_mean_z))][1:15,.(name,n_projects,median_project_mean_z,all_projects_same_direction,n_projects_with_family_FDR05,mouse_Direction,mouse_FDR)])
