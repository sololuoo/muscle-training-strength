# TR1 original-count, sample-aware technical QC. No training contrasts/outcomes.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)>=2L)
stage <- normalizePath(args[[1]],mustWork=TRUE); sample_id <- args[[2]]
suppressPackageStartupMessages({library(Matrix);library(SingleCellExperiment);library(DropletUtils);library(Seurat);library(scDblFinder)})
set.seed(20261101L)
threads <- as.integer(Sys.getenv('QC_THREADS','2')); bp <- BiocParallel::MulticoreParam(threads,progressbar=FALSE)
md <- read.delim(file.path(stage,'sample_sheet.tsv'),check.names=FALSE)
r <- md[md$sample_id==sample_id,,drop=FALSE]; stopifnot(nrow(r)==1L,file.exists(r$h5_path))
cfg <- read.delim(file.path(Sys.getenv('NUCLEI_CODE_DIR'),'config/qc_parameters.tsv'),stringsAsFactors=FALSE); par <- setNames(cfg$value,cfg$key)
npar <- function(k) as.numeric(par[[k]])
out <- file.path(stage,'samples',sample_id); dir.create(out,recursive=TRUE,showWarnings=FALSE)
if(file.exists(file.path(out,'sample_complete.tsv')))stop('Output exists: do not overwrite completed sample')
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
logf <- function(...)cat(format(Sys.time(),tz='UTC'),sample_id,...,'\n')
logf('read H5')
p <- r$h5_path; data <- rhdf5::h5read(p,'matrix/data'); i <- rhdf5::h5read(p,'matrix/indices'); ptr <- rhdf5::h5read(p,'matrix/indptr'); shape <- rhdf5::h5read(p,'matrix/shape')
ids <- as.vector(rhdf5::h5read(p,'matrix/features/id')); symbols <- as.vector(rhdf5::h5read(p,'matrix/features/name')); barcodes <- as.vector(rhdf5::h5read(p,'matrix/barcodes'))
stopifnot(!anyDuplicated(ids),!anyDuplicated(barcodes),all(is.finite(data)),all(data>=0),all(data==floor(data)))
x <- new('dgCMatrix',x=as.numeric(data),i=as.integer(i),p=as.integer(ptr),Dim=as.integer(shape),Dimnames=list(ids,barcodes));rm(data,i,ptr)
ft <- tryCatch(as.vector(rhdf5::h5read(p,'matrix/features/feature_type')),error=function(e)rep('Gene Expression',length(ids)))
x <- x[ft=='Gene Expression',,drop=FALSE];ids <- ids[ft=='Gene Expression'];symbols <- symbols[ft=='Gene Expression']
features <- data.frame(feature_id=ids,gene_symbol=symbols,feature_type='Gene Expression')
write.table(features,file.path(out,'features.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
total <- Matrix::colSums(x); genes <- Matrix::colSums(x>0); mito <- grepl('^MT-',symbols); pct_mt <- Matrix::colSums(x[mito,,drop=FALSE])/pmax(total,1)*100
br <- barcodeRanks(x,lower=npar('rank_fitting_lower_primary')); brmeta <- S4Vectors::metadata(br)
br_alt <- barcodeRanks(x,lower=npar('rank_fitting_lower_sensitivity')); altmeta <- S4Vectors::metadata(br_alt)
retain_nuclear <- brmeta$knee;knee_ratio<-max(brmeta$knee,altmeta$knee)/min(brmeta$knee,altmeta$knee)
knee_status<-if(is.finite(retain_nuclear)&&retain_nuclear>npar('min_umi_primary')&&is.finite(knee_ratio)&&knee_ratio<=npar('knee_stability_ratio_max'))'provisional_stable_nuclear_knee_pending_manual_review'else'HOLD_no_stable_nuclear_knee'
if(!is.finite(retain_nuclear)||retain_nuclear<=npar('min_umi_primary'))retain_nuclear<-Inf
write.table(data.frame(sample_id=sample_id,qc_version='v3',rank_fitting_lower=c(npar('rank_fitting_lower_primary'),npar('rank_fitting_lower_sensitivity')),knee=c(brmeta$knee,altmeta$knee),inflection=c(brmeta$inflection,altmeta$inflection),ratio=knee_ratio,knee_status=knee_status),file.path(out,'nuclear_knee_stability.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
rank_idx <- order(total,decreasing=TRUE); rank_idx <- rank_idx[total[rank_idx]>0]
selrank <- unique(round(exp(seq(0,log(max(1,length(rank_idx))),length.out=min(10000,length(rank_idx))))));j <- rank_idx[selrank]
write.table(data.frame(rank=seq_along(rank_idx)[selrank],total_umi=total[j]),file.path(out,'barcode_rank.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
logf('emptyDrops',sum(total>npar('emptydrops_ignore_primary')),'tested potential-nucleus barcodes; all <=lower ambient retained')
ed <- emptyDrops(x,lower=npar('emptydrops_lower'),ignore=npar('emptydrops_ignore_primary'),retain=retain_nuclear,niters=as.integer(npar('emptydrops_niters')),alpha=NULL,round=FALSE,BPPARAM=bp)
final_iterations<-as.integer(npar('emptydrops_niters'))
initial_candidates<-total>=npar('min_umi_primary')&genes>=npar('min_genes_primary')&pct_mt<=npar('max_mito_primary')
limited_uncertain_initial<-initial_candidates&!is.na(ed$FDR)&ed$FDR>npar('fdr_primary')&!is.na(ed$Limited)&ed$Limited
if(any(limited_uncertain_initial)){
 write.table(data.frame(barcode=barcodes[total>=500],Total=ed$Total[total>=500],PValue=ed$PValue[total>=500],FDR=ed$FDR[total>=500],Limited=ed$Limited[total>=500]),gzfile(file.path(out,'cellcalling_initial10k_tested_barcodes.tsv.gz')),sep='\t',row.names=FALSE,quote=FALSE)
 logf('Monte Carlo limited uncertain candidates',sum(limited_uncertain_initial),'one prespecified 100000-iteration retest')
 set.seed(20261101L);ed<-emptyDrops(x,lower=npar('emptydrops_lower'),ignore=npar('emptydrops_ignore_primary'),retain=retain_nuclear,niters=100000L,alpha=NULL,round=FALSE,BPPARAM=bp);final_iterations<-100000L
}
limited_uncertain_final<-initial_candidates&!is.na(ed$FDR)&ed$FDR>npar('fdr_primary')&!is.na(ed$Limited)&ed$Limited
edmeta <- S4Vectors::metadata(ed)
# Keep all >lower results and nonzero barcode summaries. Full original H5 remains immutable.
tested <- which(total>npar('emptydrops_lower'))
cc <- data.frame(sample_id=sample_id,barcode=barcodes[tested],total_umi=total[tested],detected_genes=genes[tested],pct_mt=pct_mt[tested],emptydrops_pvalue=ed$PValue[tested],emptydrops_fdr=ed$FDR[tested],emptydrops_limited=ed$Limited[tested])
cc$knee_retained <- cc$total_umi > edmeta$retain
cc$called_primary <- !is.na(cc$emptydrops_fdr)&cc$emptydrops_fdr<=npar('fdr_primary')
cc$called_relaxed <- !is.na(cc$emptydrops_fdr)&cc$emptydrops_fdr<=npar('fdr_relaxed')
write.table(cc,gzfile(file.path(out,'cellcalling_preserved_gt100_barcodes.tsv.gz')),sep='\t',row.names=FALSE,quote=FALSE)
write.table(data.frame(key=c('emptydrops_lower','emptydrops_initial_niters','retain','knee','inflection','n_raw_barcodes','n_nonzero_barcodes','n_tested','seed','alpha','ignore','final_niters','limited_uncertain_initial','limited_uncertain_final','rank_fitting_lower','knee_ratio'),value=c(npar('emptydrops_lower'),npar('emptydrops_niters'),edmeta$retain,brmeta$knee,brmeta$inflection,ncol(x),sum(total>0),sum(!is.na(ed$PValue)),20261101,edmeta$alpha,npar('emptydrops_ignore_primary'),final_iterations,sum(limited_uncertain_initial),sum(limited_uncertain_final),npar('rank_fitting_lower_primary'),knee_ratio)),file.path(out,'cellcalling_thresholds.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
ambient <- Matrix::rowSums(x[,total>0 & total<=npar('emptydrops_lower'),drop=FALSE]);ambient <- ambient/sum(ambient)
write.table(data.frame(features,ambient_fraction=ambient),file.path(out,'ambient_profile.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
# Only primary-prefilter candidates define the primary representation.
q <- which(cc$called_primary & cc$total_umi>=npar('min_umi_primary') & cc$detected_genes>=npar('min_genes_primary') & cc$pct_mt<=npar('max_mito_primary'))
stopifnot(length(q)>=100L)
counts <- x[,tested[q],drop=FALSE]
obs <- cc[q,,drop=FALSE];rownames(obs)<-obs$barcode
obs$primary_prefilter <- obs$called_primary & obs$total_umi>=npar('min_umi_primary') & obs$detected_genes>=npar('min_genes_primary') & obs$pct_mt<=npar('max_mito_primary')
obs$high_umi_flag <- log1p(obs$total_umi)>median(log1p(obs$total_umi))+3*mad(log1p(obs$total_umi))
obs$high_genes_flag <- log1p(obs$detected_genes)>median(log1p(obs$detected_genes))+3*mad(log1p(obs$detected_genes))
logf('scDblFinder on',ncol(counts),'QC candidate nuclei')
sce <- SingleCellExperiment(list(counts=counts))
sce <- scDblFinder(sce,clusters=TRUE,dbr=npar('expected_doublet_rate'),dbr.per1k=0.008,BPPARAM=bp,verbose=TRUE)
obs$doublet_score <- sce$scDblFinder.score; obs$doublet_class <- as.character(sce$scDblFinder.class)
rm(sce);gc()
# Seurat is used only for RNA-only technical representation; scaled values never enter pseudobulk.
logf('RNA-only technical clustering')
obj <- CreateSeuratObject(counts=counts,min.cells=0,min.features=0)
obj <- NormalizeData(obj,verbose=FALSE); obj <- FindVariableFeatures(obj,nfeatures=2000,verbose=FALSE)
obj <- ScaleData(obj,features=VariableFeatures(obj),verbose=FALSE)
obj <- RunPCA(obj,npcs=30,verbose=FALSE,seed.use=20261101)
obj <- FindNeighbors(obj,dims=1:25,verbose=FALSE)
obj <- FindClusters(obj,resolution=npar('cluster_resolution'),verbose=FALSE,random.seed=20261101)
obs$cluster <- as.character(Idents(obj))
# SoupX sensitivity only. Annotation evidence may use corrected values; raw counts never replaced.
soup_status <- 'not_available';rho<-NA_real_;adj<-NULL
if(requireNamespace('SoupX',quietly=TRUE)){
 logf('SoupX contamination sensitivity')
 tryCatch({
   sx <- x;rownames(sx)<-make.unique(symbols);sx2<-counts;rownames(sx2)<-rownames(sx)
   sc <- SoupX::SoupChannel(tod=sx,toc=sx2,calcSoupProfile=FALSE)
   sc <- SoupX::setSoupProfile(sc,data.frame(est=ambient,counts=ambient*sum(total[total<=npar('emptydrops_lower')]),row.names=rownames(sx)))
   sc <- SoupX::setClusters(sc,setNames(obs$cluster,obs$barcode));sc <- SoupX::autoEstCont(sc,doPlot=FALSE,forceAccept=FALSE)
   adj <- SoupX::adjustCounts(sc,roundToInt=TRUE);rownames(adj)<-ids
   rho<-median(sc$metaData$rho);soup_status<-'estimated_adjusted_sensitivity_only'
   saveRDS(adj,file.path(out,'soupx_adjusted_counts_sensitivity.rds'),compress=FALSE)
 },error=function(e){soup_status<<-paste0('failed: ',conditionMessage(e));logf(soup_status)})
}
write.table(data.frame(sample_id=sample_id,status=soup_status,rho=rho),file.path(out,'soupx_status.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
# Multi-gene cluster evidence, broad negatives, and unknown/mixed labels; markers are annotation only.
source(file.path(Sys.getenv('NUCLEI_CODE_DIR'),'annotate.R'))
anno <- if(!is.null(adj))adj else counts
ann <- qc_annotation(anno,obs$cluster,symbols,ids,sample_id,npar)
rawann <- qc_annotation(counts,obs$cluster,symbols,ids,sample_id,npar)
obs$cell_type<-ann$label;obs$annotation_confidence<-ann$confidence;obs$cell_type_raw_annotation<-rawann$label
obs$broad_type<-ann$broad
sets<-ann$sets;evidence<-ann$evidence
for(cl in names(ann$details))write.table(ann$details[[cl]],file.path(out,paste0('cluster_',cl,'_marker_evidence.tsv')),sep='\t',row.names=FALSE,quote=FALSE)
write.table(as.data.frame(table(raw_label=rawann$label,corrected_label=ann$label)),file.path(out,'raw_corrected_annotation_confusion.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
# Ambient validation is conditional on estimated correction plus marker preservation.
av<-list()
for(cl in sort(unique(obs$cluster))){
 j<-which(obs$cluster==cl);broad<-ann$broad[j[1]];gs<-sets[[broad]];pos<-which(symbols%in%gs);neg<-which(symbols%in%setdiff(unique(unlist(sets)),gs))
 posraw<-if(length(pos))sum(counts[pos,j,drop=FALSE])else 0;negraw<-if(length(neg))sum(counts[neg,j,drop=FALSE])else 0
 retention<-if(!is.null(adj)&&posraw>0)sum(adj[pos,j,drop=FALSE])/posraw else NA_real_
 negret<-if(!is.null(adj)&&negraw>0)sum(adj[neg,j,drop=FALSE])/negraw else NA_real_
 status<-if(is.null(adj))'HOLD_no_validated_correction' else if(broad%in%c('Unknown','Mixed'))'HOLD_uncertain_annotation' else if(!is.finite(rho)||rho>.3||!is.finite(retention)||retention<.5)'HOLD_contamination_or_marker_loss' else 'provisional_pass_pending_manual_review'
 av[[cl]]<-data.frame(sample_id=sample_id,cluster=cl,cell_type=ann$label[j[1]],broad_type=broad,n_nuclei=length(j),rho=rho,positive_marker_count_retention=retention,negative_lineage_count_retention=negret,raw_corrected_label_agreement=mean(rawann$label[j]==ann$label[j]),ambient_status=status)
}
av<-do.call(rbind,av);write.table(av,file.path(out,'ambient_annotation_validation.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
obs$ambient_status<-av$ambient_status[match(obs$cluster,av$cluster)]
# Small-sample clustering resolution sensitivity is descriptive, never selected by outcome.
if(sample_id %in% c('Sample_1','Sample_10')){
 for(res in c(.2,.6)){
  zz<-FindClusters(obj,resolution=res,verbose=FALSE,random.seed=20261101);cl2<-as.character(Idents(zz));a2<-qc_annotation(anno,cl2,symbols,ids,sample_id,npar)
  write.table(data.frame(barcode=obs$barcode,resolution=res,cluster=cl2,cell_type=a2$label,main_cell_type=obs$cell_type),file.path(out,paste0('resolution_',res,'_labels.tsv')),sep='\t',row.names=FALSE,quote=FALSE)
 }
}
# Cell-level lineage support guards ambient-only marker transfer at cluster boundaries.
myomarkers<-which(symbols%in%sets$Myonuclei);obs$myonuclear_marker_genes_detected<-Matrix::colSums(anno[myomarkers,,drop=FALSE]>0)
obs$ambient_profile_cosine<-as.numeric(Matrix::crossprod(ambient,counts))/pmax(sqrt(sum(ambient^2))*sqrt(Matrix::colSums(counts^2)),1e-12)
obs$qc_version<-'v3';obs$knee_status<-knee_status;obs$cellcalling_limited_uncertain_remaining<-sum(limited_uncertain_final)
obs$primary_keep<-obs$primary_prefilter & obs$doublet_class=='singlet'
obs$strict_keep<-obs$called_primary & obs$total_umi>=npar('min_umi_strict') & obs$detected_genes>=npar('min_genes_strict') & obs$pct_mt<=npar('max_mito_strict') & obs$doublet_class=='singlet'
obs$relaxed_keep<-obs$doublet_class=='singlet'
obs$no_doublet_exclusion_keep<-obs$primary_prefilter
for(k in c('donor_id','leg','trained_status','disease_group'))obs[[k]]<-r[[k]]
write.table(obs,gzfile(file.path(out,'nuclei_qc_annotations.tsv.gz')),sep='\t',row.names=FALSE,quote=FALSE)
write.table(evidence,file.path(out,'cluster_annotation_evidence.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
saveRDS(list(counts=counts,features=features,obs=obs,provenance=list(qc_version='v3',cellcalling_ignore=npar('emptydrops_ignore_primary'),nuclear_knee=retain_nuclear,knee_status=knee_status,raw_h5=as.character(p),count_layer='raw uncorrected integer counts',emptydrops_lower=npar('emptydrops_lower'),soupx_status=soup_status)),file.path(out,'raw_counts_qc_candidate_object.rds'),compress=FALSE)
# Original counts only, each sensitivity retains its own counts and membership.
for(scenario in c('primary','strict','no_doublet_exclusion')){
 keep<-obs[[paste0(scenario,'_keep')]]
 labels<-sort(unique(obs$cell_type[keep])); pb<-sapply(labels,function(ct)Matrix::rowSums(counts[,keep & obs$cell_type==ct,drop=FALSE]))
 if(is.null(dim(pb)))pb<-matrix(pb,ncol=1,dimnames=list(ids,labels))
 rownames(pb)<-ids;colnames(pb)<-labels
 stopifnot(sum(pb)==sum(counts[,keep,drop=FALSE]),all(pb==floor(pb)),all(pb>=0))
 saveRDS(Matrix(pb,sparse=TRUE),file.path(out,paste0('pseudobulk_raw_',scenario,'.rds')),compress=FALSE)
 if(!is.null(adj)){pb_adj<-sapply(labels,function(ct)Matrix::rowSums(adj[,keep & obs$cell_type==ct,drop=FALSE]));if(is.null(dim(pb_adj)))pb_adj<-matrix(pb_adj,ncol=1,dimnames=list(ids,labels));rownames(pb_adj)<-ids;colnames(pb_adj)<-labels;saveRDS(Matrix(pb_adj,sparse=TRUE),file.path(out,paste0('pseudobulk_soupx_sensitivity_',scenario,'.rds')),compress=FALSE)}
pbmeta<-data.frame(qc_version='v3',knee_status=knee_status,n_cellcalling_limited_uncertain_remaining=sum(limited_uncertain_final),sample_id=sample_id,donor_id=r$donor_id,leg=r$leg,trained_status=r$trained_status,disease_group=r$disease_group,scenario=scenario,cell_type=labels,n_nuclei=vapply(labels,function(ct)sum(keep & obs$cell_type==ct),integer(1)),library_umi=as.numeric(colSums(pb)),detected_genes=as.integer(colSums(pb>0)),fraction_ambient_provisional_pass=vapply(labels,function(ct)mean(obs$ambient_status[keep & obs$cell_type==ct]=='provisional_pass_pending_manual_review'),numeric(1)),annotation_status='manual_review_pending')
 write.table(pbmeta,file.path(out,paste0('pseudobulk_metadata_',scenario,'.tsv')),sep='\t',row.names=FALSE,quote=FALSE)
}
# Sample PCA coordinates retained for technical checks; no integrated representation.
pc<-Embeddings(obj,'pca');write.table(data.frame(barcode=rownames(pc),pc),gzfile(file.path(out,'rna_pca.tsv.gz')),sep='\t',row.names=FALSE,quote=FALSE)
write.table(data.frame(qc_version='v3',knee_status=knee_status,n_cellcalling_limited_uncertain_remaining=sum(limited_uncertain_final),sample_id=sample_id,n_candidates=nrow(obs),n_primary=sum(obs$primary_keep),n_strict=sum(obs$strict_keep),n_relaxed=sum(obs$relaxed_keep),n_doublet=sum(obs$doublet_class=='doublet'),n_unknown=sum(obs$primary_keep & obs$cell_type%in%c('Unknown','Mixed','Myonuclei_unresolved')),soupx_rho=rho,soupx_status=soup_status),file.path(out,'sample_complete.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
logf('COMPLETE')
