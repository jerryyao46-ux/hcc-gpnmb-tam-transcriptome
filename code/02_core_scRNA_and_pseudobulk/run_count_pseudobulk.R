# Paired sample-level edgeR quasi-likelihood analysis from genuine integer counts.
suppressPackageStartupMessages({library(edgeR); library(limma)})
set.seed(42)
base <- file.path(getwd(),'06_manuscript','纯生信中文稿_20260911','pseudobulk_extension')
inp <- file.path(base,'input'); out <- file.path(base,'results')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
sets <- readRDS(file.path(inp,'hallmark_sets.rds'))
read_source <- function(nm, comp='broad_myeloid') {
  f <- paste0(nm,'_',comp)
  list(counts=readRDS(file.path(inp,paste0(f,'_counts.rds'))),meta=read.csv(file.path(inp,paste0(f,'_columns.csv')),check.names=FALSE))
}
combine_sources <- function(nms,comp='broad_myeloid') {
  z <- lapply(nms,read_source,comp=comp)
  common <- Reduce(intersect,lapply(z,function(x) rownames(x$counts)))
  list(counts=do.call(cbind,lapply(z,function(x) x$counts[common,,drop=FALSE])),meta=do.call(rbind,lapply(z,`[[`,'meta')))
}
summaries <- list(); tests <- list(); cameras <- list(); candidates <- list()
requested <- commandArgs(trailingOnly=TRUE)
fit_one <- function(dat,name,drop_datasets=character()) {
  if(length(requested) && !name %in% requested) {
    prev <- read.csv(file.path(out,'model_summary.csv'))
    summaries[[name]] <<- prev[prev$model==name,,drop=FALSE]
    tt <- read.csv(file.path(out,paste0(name,'_all_genes.csv')))
    tests[[name]] <<- tt
    cameras[[name]] <<- read.csv(file.path(out,paste0(name,'_hallmark_camera.csv')))
    candidates[[name]] <<- tt[tt$gene %in% c('SPP1','APOE','FABP5','LGALS3','TREM2'),]
    return(invisible(NULL))
  }
  meta <- dat$meta; counts <- dat$counts
  stopifnot(identical(colnames(counts),meta$column_id))
  tab <- table(meta$sample_unit,meta$group)
  pairs <- rownames(tab)[rowSums(tab==1)==2]
  low_n <- unique(meta$sample_unit[meta$n_cells<20])
  valid <- pairs[!pairs %in% low_n]
  keep_col <- meta$sample_unit %in% valid & !meta$dataset %in% drop_datasets
  selection <- transform(meta,in_model=keep_col,model=name,min_cells_per_group=20L)
  write.csv(selection,file.path(out,paste0(name,'_library_selection.csv')),row.names=FALSE)
  meta <- meta[keep_col,,drop=FALSE]; counts <- counts[,keep_col,drop=FALSE]
  if(length(unique(meta$sample_unit))<4) stop('Too few paired units in ',name)
  meta$sample_unit <- factor(meta$sample_unit)
  meta$group <- factor(meta$group,levels=c('GPNMB-low','GPNMB-high'))
  design <- model.matrix(~sample_unit+group,data=meta)
  stopifnot(qr(design)$rank==ncol(design),nrow(design)>ncol(design))
  y <- DGEList(counts=counts)
  keep_gene <- filterByExpr(y,group=meta$group,min.count=10,min.total.count=15)
  y <- y[keep_gene,,keep.lib.sizes=FALSE]
  y <- calcNormFactors(y,method='TMM')
  y <- estimateDisp(y,design,robust=TRUE)
  fit <- glmQLFit(y,design,robust=TRUE)
  qlf <- glmQLFTest(fit,coef=ncol(design))
  saveRDS(list(y=y,fit=fit,qlf=qlf,design=design,meta=meta),file.path(out,paste0(name,'_fitted_model.rds')))
  tt <- topTags(qlf,n=Inf,sort.by='none')$table
  tt$gene <- rownames(tt)
  # GPNMB was used to select groups and is not an inferential outcome.
  tt <- tt[tt$gene!='GPNMB',,drop=FALSE]
  tt$FDR <- p.adjust(tt$PValue,'BH')
  tt$model <- name
  stopifnot(all(is.finite(tt$PValue)),all(tt$PValue>=0 & tt$PValue<=1),all(tt$FDR>=0 & tt$FDR<=1))
  tt <- tt[order(tt$FDR,-abs(tt$logFC)),c('gene','logFC','logCPM','F','PValue','FDR','model')]
  write.csv(tt,file.path(out,paste0(name,'_all_genes.csv')),row.names=FALSE)
  norm <- transform(meta,raw_library_size=colSums(counts),filtered_library_size=y$samples$lib.size,TMM_factor=y$samples$norm.factors,effective_library_size=y$samples$lib.size*y$samples$norm.factors)
  write.csv(norm,file.path(out,paste0(name,'_normalization.csv')),row.names=FALSE)
  vv <- voom(y,design,plot=FALSE)
  vv <- vv[rownames(vv$E)!='GPNMB',]
  indices <- lapply(sets,function(s) which(rownames(vv$E) %in% s))
  indices <- indices[lengths(indices)>=10 & lengths(indices)<=500]
  cam <- camera(vv,index=indices,design=design,contrast=ncol(design),inter.gene.cor=.01,sort=FALSE)
  cam$pathway <- rownames(cam); cam$model <- name
  cam$FDR <- p.adjust(cam$PValue,'BH')
  write.csv(cam,file.path(out,paste0(name,'_hallmark_camera.csv')),row.names=FALSE)
  saveRDS(list(meta=meta,design=design,logCPM=cpm(y,log=TRUE,prior.count=2),all_genes=tt,camera=cam),file.path(out,paste0(name,'_plot_data.rds')))
  summary <- data.frame(model=name,n_pairs=length(unique(meta$sample_unit)),n_cells=sum(meta$n_cells),n_genes_tested=nrow(tt),n_up_FDR05=sum(tt$FDR<.05 & tt$logFC>0),n_down_FDR05=sum(tt$FDR<.05 & tt$logFC<0),n_up_FDR05_LFC05=sum(tt$FDR<.05 & tt$logFC>=.5),n_down_FDR05_LFC05=sum(tt$FDR<.05 & tt$logFC<=-.5),n_hallmarks_tested=nrow(cam),n_hallmarks_FDR05=sum(cam$FDR<.05),median_cells_low=median(meta$n_cells[meta$group=='GPNMB-low']),median_cells_high=median(meta$n_cells[meta$group=='GPNMB-high']))
  print(summary); flush.console()
  summaries[[name]] <<- summary
  tests[[name]] <<- tt
  cameras[[name]] <<- cam
  candidates[[name]] <<- tt[tt$gene %in% c('SPP1','APOE','FABP5','LGALS3','TREM2'),]
  invisible(NULL)
}
d <- read_source('discovery')
fit_one(d,'discovery_broad')
fit_one(d,'discovery_without_GSE166635',drop_datasets='GSE166635')
exnames <- c('GSE242889','GSE282343','GSE282701','GSE290925')
ex <- combine_sources(exnames)
fit_one(ex,'external_broad_qc20')
fit_one(ex,'external_without_GSE282343',drop_datasets='GSE282343')
for(nm in exnames) fit_one(read_source(nm),paste0(nm,'_broad_qc20'))
fit_one(read_source('discovery','restricted_macrophage'),'discovery_restricted_TAM')
fit_one(combine_sources(setdiff(exnames,'GSE282343'),'restricted_macrophage'),'external_strict_macrophage')
write.csv(do.call(rbind,summaries),file.path(out,'model_summary.csv'),row.names=FALSE)
write.csv(do.call(rbind,candidates),file.path(out,'candidate_markers_all_models.csv'),row.names=FALSE)
write.csv(do.call(rbind,cameras),file.path(out,'hallmark_all_models.csv'),row.names=FALSE)
cmp <- merge(tests[['discovery_broad']],tests[['external_broad_qc20']],by='gene',suffixes=c('_discovery','_external'))
cmp$same_direction <- sign(cmp$logFC_discovery)==sign(cmp$logFC_external)
cmp$both_FDR05 <- cmp$FDR_discovery<.05 & cmp$FDR_external<.05
cmp$replicated_effect05 <- cmp$both_FDR05 & cmp$same_direction & abs(cmp$logFC_discovery)>=.5 & abs(cmp$logFC_external)>=.5
write.csv(cmp,file.path(out,'discovery_external_all_common_genes.csv'),row.names=FALSE)
rep <- data.frame(n_common=nrow(cmp),spearman_logFC=cor(cmp$logFC_discovery,cmp$logFC_external,method='spearman'),n_discovery_FDR05=sum(cmp$FDR_discovery<.05),n_discovery_FDR05_same_direction=sum(cmp$FDR_discovery<.05 & cmp$same_direction),n_both_FDR05_same_direction=sum(cmp$both_FDR05 & cmp$same_direction),n_both_FDR05_effect05_same_direction=sum(cmp$replicated_effect05))
write.csv(rep,file.path(out,'replication_summary.csv'),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,'model_session.txt'))
writeLines('All ten planned models completed; GPNMB excluded from all inferential tables.',file.path(out,'COMPLETED.txt'))
print(rep)
