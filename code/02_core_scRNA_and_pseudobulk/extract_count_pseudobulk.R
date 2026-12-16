# Aggregate untransformed RNA counts by specimen and GPNMB group.
# Existing cell annotations are retained; external broad myeloid selection uses QC20.
suppressPackageStartupMessages(library(Matrix))
set.seed(42)
base <- file.path(getwd(), '06_manuscript', '纯生信中文稿_20260911')
ev <- file.path(base, 'evidence')
out <- file.path(base, 'pseudobulk_extension', 'input')
dir.create(out, recursive=TRUE, showWarnings=FALSE)
read_ev <- function(x) read.csv(file.path(ev,x),check.names=FALSE)
ds <- read_ev('stats_myeloid_cell_selection.csv')
dp <- read_ev('stats_primary_cell_selection.csv')
es <- read_ev('stats_external_myeloid_qc20_cell_selection.csv')
ep <- read_ev('stats_external_macrophage_sensitivity_cell_selection.csv')
sources <- c(discovery='03_sc_annotation_GPNMB/output_v2/processed/HCC_annotated_v2.rds',
  setNames(file.path('05_sc_validation/input/processed_annotated',paste0(c('GSE242889','GSE282343','GSE282701','GSE290925'),'_annotated.rds')),c('GSE242889','GSE282343','GSE282701','GSE290925')))
manifest <- list()
for(nm in names(sources)) {
  cat('Reading',nm,'\n'); flush.console()
  obj <- readRDS(sources[[nm]])
  rna <- methods::slot(obj,'assays')[['RNA']]
  counts <- methods::slot(rna,'layers')[['counts']]
  stopifnot(inherits(counts,'dgCMatrix'),all(counts@x>=0),all(counts@x==round(counts@x)))
  features <- attr(methods::slot(rna,'features'),'dimnames')[[1]]
  cells <- attr(methods::slot(rna,'cells'),'dimnames')[[1]]
  stopifnot(length(features)==nrow(counts),length(cells)==ncol(counts),!anyDuplicated(features),!anyDuplicated(cells))
  rownames(counts) <- features; colnames(counts) <- cells
  md <- methods::slot(obj,'meta.data')
  if(nm=='discovery') {
    broad <- ds[ds$eligible_primary_cell & ds$is_myeloid & ds$group %in% c('GPNMB-high','GPNMB-low'),c('cell_id','dataset','sample_unit','group')]
    strict <- dp[dp$eligible_primary & dp$is_tam & dp$primary_local_group %in% c('GPNMB-high','GPNMB-low'),c('cell_id','dataset','sample_unit','primary_local_group')]
    names(strict)[4] <- 'group'
  } else {
    broad <- es[es$dataset==nm & es$eligible_primary_cell & es$is_myeloid & es$group %in% c('GPNMB-high','GPNMB-low'),c('cell_id','dataset','sample_unit','group')]
    strict <- ep[ep$dataset==nm & ep$eligible_primary_cell & ep$is_myeloid & ep$group %in% c('GPNMB-high','GPNMB-low'),c('cell_id','dataset','sample_unit','group')]
    # QC20 removed cells only from GSE282343, which has no strict labels.
    # Assert the strict selection is identical under the additional QC gate.
    qc_source <- es[es$dataset==nm,]
    stopifnot(all(qc_source$passed_additional_qc[match(strict$cell_id,qc_source$cell_id)]))
  }
  for(comp in c('broad_myeloid','restricted_macrophage')) {
    sel <- if(comp=='broad_myeloid') broad else strict
    if(!nrow(sel)) next
    stopifnot(!anyDuplicated(sel$cell_id),all(sel$cell_id %in% cells))
    ids <- paste(sel$sample_unit,sel$group,sep='__')
    lev <- unique(ids)
    design <- sparseMatrix(i=seq_len(nrow(sel)),j=match(ids,lev),x=1,dims=c(nrow(sel),length(lev)))
    pb <- as.matrix(counts[,sel$cell_id,drop=FALSE] %*% design)
    rownames(pb) <- features; colnames(pb) <- lev
    meta <- sel[match(lev,ids),c('dataset','sample_unit','group')]
    meta$column_id <- lev
    meta$n_cells <- as.integer(table(factor(ids,levels=lev)))
    meta$library_size <- colSums(pb)
    meta$compartment <- comp
    stopifnot(sum(pb)==sum(counts[,sel$cell_id]), all(pb==round(pb)))
    saveRDS(pb,file.path(out,paste0(nm,'_',comp,'_counts.rds')))
    write.csv(meta,file.path(out,paste0(nm,'_',comp,'_columns.csv')),row.names=FALSE)
    manifest[[paste(nm,comp)]] <- data.frame(source=nm,compartment=comp,n_features=nrow(pb),n_specimens=length(unique(meta$sample_unit)),n_group_libraries=ncol(pb),n_cells=sum(meta$n_cells),counts_sum=sum(pb),source_rds=sources[[nm]])
    cat(nm,comp,dim(pb),'cells',sum(meta$n_cells),'\n'); flush.console()
  }
  rm(obj,rna,counts,md); gc()
}
write.csv(do.call(rbind,manifest),file.path(out,'aggregation_manifest.csv'),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,'extraction_session.txt'))
