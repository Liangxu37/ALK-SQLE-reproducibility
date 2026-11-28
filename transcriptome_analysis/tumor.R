#!/usr/bin/env Rscript
# Refit the SQLE contrasts from study-normalized expression for both tumor series.
suppressPackageStartupMessages({library(limma); library(data.table)})
args <- commandArgs(trailingOnly=TRUE)
run <- normalizePath(args[1])
project <- file.path(run, 'project')
base <- 'results/analysis_v4/lorlatinib_tumor'
outputs <- list()
for (series in c('acute','dt')) {
    md <- fread(file.path(project,base,series,'sample_metadata.tsv'))
    path <- if (series=='acute') file.path(project,base,series,'analysis_normalized_counts.tsv.gz') else
        file.path(project,'inputs/analysis_v4/lorlatinib_tumor/GSE188406_gene_log2_SSTRMA.tsv.gz')
    tab <- fread(cmd=paste('gzip -dc',shQuote(path)))
    x <- as.matrix(tab[, -1])
    rownames(x) <- tab[[1]]
    for (line in unique(md$cell_line)) for (hrs in sort(unique(md[cell_line==line,duration_h]))) {
        sm <- md[cell_line==line & duration_h==hrs]
        mat <- x[,sm$sample_id,drop=FALSE]
        if (series=='acute') mat <- log2(mat[rowSums(mat>=10)>=3,,drop=FALSE]+1)
        sm[,treatment:=factor(treatment,levels=intersect(c('Control','Alectinib','Brigatinib','Lorlatinib'),as.character(treatment)))]
        design <- model.matrix(~0+treatment, as.data.frame(sm))
        colnames(design) <- levels(sm$treatment)
        contrasts <- c('Lorlatinib-Control','Alectinib-Control','Brigatinib-Control','Lorlatinib-Alectinib','Lorlatinib-Brigatinib')
        contrasts <- contrasts[vapply(strsplit(contrasts,'-'),function(parts) all(parts %in% colnames(design)),logical(1))]
        C <- makeContrasts(contrasts=contrasts, levels=design)
        fit <- eBayes(contrasts.fit(lmFit(mat, design),C), trend=TRUE, robust=TRUE)
        for (i in seq_along(contrasts)) {
            tab <- topTable(fit,coef=i,number=Inf,sort.by='none',confint=TRUE)
            model <- paste(series,line,paste0(hrs,'h'),gsub('-','_vs_',contrasts[i],fixed=TRUE),sep='__')
            outputs[[model]] <- data.table(model=model,effect=tab['SQLE','logFC'],ci_low=tab['SQLE','CI.L'],ci_high=tab['SQLE','CI.R'],p_value=tab['SQLE','P.Value'],genomewide_BH=tab['SQLE','adj.P.Val'])
        }
    }
}
result <- rbindlist(outputs)
reference <- fread(file.path(run,'figures/S3/data/Review_C_SQLE_tumour_all_contrasts.csv'))
index <- match(reference$model,result$model)
stopifnot(!anyNA(index))
delta <- sapply(setdiff(names(result),'model'), function(name) max(abs(result[[name]][index]-reference[[name]])))
stopifnot(all(delta<1e-8))
dir.create(file.path(run,'tumor'),showWarnings=FALSE)
fwrite(result,file.path(run,'tumor/SQLE_all_contrasts.tsv'),sep='\t')
fwrite(data.table(column=names(delta),max_abs_error=as.numeric(delta)),file.path(run,'tumor/verified.tsv'),sep='\t')
cat('Published primary contrasts:',length(index),' total fitted contrasts:',nrow(result),' maximum difference:',max(delta),'\n')
