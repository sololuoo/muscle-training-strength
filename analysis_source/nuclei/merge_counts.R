#!/usr/bin/env Rscript
# E-MTAB-15009 technical cohort includes all 19 donors, including the author-excluded pair.
suppressPackageStartupMessages(library(Matrix))
root <- normalizePath(commandArgs(TRUE)[1],mustWork=TRUE)
md <- read.delim(file.path(root,"sample_sheet.tsv"))
out <- file.path(root,"pseudobulk")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
reference <- read.delim(file.path(root,"samples",md$sample_id[1],"features.tsv"))
for(sid in md$sample_id){
  features <- read.delim(file.path(root,"samples",sid,"features.tsv"))
  stopifnot(identical(reference$feature_id,features$feature_id))
}
write.table(reference,file.path(out,"features.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
scenarios <- c("primary_review_refined","strict_review_refined","no_doublet_exclusion_review_refined",
               "primary","strict","no_doublet_exclusion","primary_broad")
merge_layer <- function(scenario,ambient){
  matrices <- list()
  metadata <- list()
  upstream <- if(ambient) "pseudobulk_soupx_sensitivity_" else "pseudobulk_raw_"
  for(sid in md$sample_id){
    folder <- file.path(root,"samples",sid)
    path <- file.path(folder,paste0(upstream,scenario,".rds"))
    if(ambient && !file.exists(path)) next
    counts <- readRDS(path)
    meta <- read.delim(file.path(folder,paste0("pseudobulk_metadata_",scenario,".tsv")))
    stopifnot(ncol(counts)==nrow(meta),identical(colnames(counts),meta$cell_type),
              identical(rownames(counts),reference$feature_id),all(counts@x>=0))
    if(!ambient) stopifnot(all(counts@x==floor(counts@x)),all(Matrix::colSums(counts)==meta$library_umi))
    meta$pseudobulk_id <- paste(meta$sample_id,meta$cell_type,sep="__")
    if(ambient){
      meta$corrected_sensitivity_umi <- as.numeric(Matrix::colSums(counts))
      meta$count_layer <- "SoupX estimated corrected sensitivity; not observed original UMI"
    }
    colnames(counts) <- meta$pseudobulk_id
    matrices[[sid]] <- counts
    metadata[[sid]] <- meta
  }
  if(!length(matrices)) return(invisible(NULL))
  counts <- do.call(cbind,matrices)
  meta <- do.call(rbind,metadata)
  stopifnot(!anyDuplicated(colnames(counts)),ncol(counts)==nrow(meta))
  stem <- paste0(if(ambient) "soupx_estimated_sensitivity_" else "raw_counts_",scenario)
  meta_stem <- paste0(if(ambient) "soupx_estimated_metadata_" else "metadata_",scenario)
  Matrix::writeMM(counts,file.path(out,paste0(stem,".mtx")))
  saveRDS(counts,file.path(out,paste0(stem,".rds")),compress=FALSE)
  write.table(meta,file.path(out,paste0(meta_stem,".tsv")),sep="\t",quote=FALSE,row.names=FALSE)
  message(stem, "   ", nrow(counts), " × ", ncol(counts))
}
for(scenario in scenarios) merge_layer(scenario,FALSE)
for(scenario in setdiff(scenarios,"primary_broad")) merge_layer(scenario,TRUE)
