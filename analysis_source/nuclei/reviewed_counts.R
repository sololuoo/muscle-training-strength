# Rebuild primary raw-count PB using independently supported clusters, retaining every nucleus.
args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)>=1);stage<-normalizePath(args[[1]],mustWork=TRUE)
python <- Sys.getenv("NUCLEI_PYTHON","python")
review_script <- file.path(Sys.getenv("NUCLEI_CODE_DIR"),"review_memberships.py")
stopifnot(system2(python,c(shQuote(review_script),shQuote(stage)))==0L)
suppressPackageStartupMessages(library(Matrix))
md<-read.delim(file.path(stage,'sample_sheet.tsv'));sids<-if(length(args)>1)args[-1]else md$sample_id
receipts<-list()
for(sid in sids){
 d<-file.path(stage,'samples',sid);mp<-file.path(d,'review_refined_primary_membership.tsv.gz');if(!file.exists(mp))next
 a<-readRDS(file.path(d,'raw_counts_qc_candidate_object.rds'));stopifnot(a$provenance$qc_version=='v3');o<-a$obs;v<-read.delim(mp,check.names=FALSE)
 stopifnot(!anyDuplicated(v$barcode),identical(v$barcode,o$barcode[o$primary_keep]),all(v$original_label==o$cell_type[o$primary_keep]),all(v$qc_version=='v3'))
 o$cell_type_original<-o$cell_type;mapping<-unique(v[,c('cluster','reviewed_label')]);stopifnot(!anyDuplicated(mapping$cluster));o$cell_type<-mapping$reviewed_label[match(o$cluster,mapping$cluster)];o$cell_type[is.na(o$cell_type)]<-'Unknown';o$annotation_revision<-'review_refined_v1'
 write.table(o,gzfile(file.path(d,'review_refined_nuclei_qc_annotations.tsv.gz')),sep='\t',row.names=FALSE,quote=FALSE)
 for(sc in c('primary_review_refined','strict_review_refined','no_doublet_exclusion_review_refined')){
  keep<-if(sc=='primary_review_refined')o$primary_keep else if(sc=='strict_review_refined')o$strict_keep else o$primary_prefilter
  labels<-sort(unique(o$cell_type[keep]));pb<-sapply(labels,function(ct)Matrix::rowSums(a$counts[,keep&o$cell_type==ct,drop=FALSE]));if(is.null(dim(pb)))pb<-matrix(pb,ncol=1);rownames(pb)<-a$features$feature_id;colnames(pb)<-labels
  stopifnot(all(pb>=0),all(pb==floor(pb)),sum(pb)==sum(a$counts[,keep,drop=FALSE]))
  saveRDS(Matrix(pb,sparse=TRUE),file.path(d,paste0('pseudobulk_raw_',sc,'.rds')),compress=FALSE)
  m<-data.frame(qc_version='v3',annotation_revision='review_refined_v1',knee_status=o$knee_status[1],n_cellcalling_limited_uncertain_remaining=o$cellcalling_limited_uncertain_remaining[1],sample_id=sid,donor_id=o$donor_id[1],leg=o$leg[1],trained_status=o$trained_status[1],disease_group=o$disease_group[1],scenario=sc,cell_type=labels,n_nuclei=vapply(labels,function(ct)sum(keep&o$cell_type==ct),integer(1)),library_umi=as.numeric(colSums(pb)),detected_genes=as.integer(colSums(pb>0)),fraction_ambient_provisional_pass=vapply(labels,function(ct)mean(o$ambient_status[keep&o$cell_type==ct]=='provisional_pass_pending_manual_review'),numeric(1)),annotation_status='independently_review_refined; verify version/hash-bound manual table',membership_sha256=digest::digest(file=mp,algo='sha256'))
  write.table(m,file.path(d,paste0('pseudobulk_metadata_',sc,'.tsv')),sep='\t',row.names=FALSE,quote=FALSE)
  adjp<-file.path(d,'soupx_adjusted_counts_sensitivity.rds');if(file.exists(adjp)){adj<-readRDS(adjp);z<-sapply(labels,function(ct)Matrix::rowSums(adj[,keep&o$cell_type==ct,drop=FALSE]));rownames(z)<-a$features$feature_id;colnames(z)<-labels;saveRDS(Matrix(z,sparse=TRUE),file.path(d,paste0('pseudobulk_soupx_sensitivity_',sc,'.rds')),compress=FALSE)}
 }
 receipts[[sid]]<-data.frame(sample_id=sid,qc_version='v3',annotation_revision='review_refined_v1',n_primary=sum(o$primary_keep),n_downgraded=sum(v$original_label!=v$reviewed_label),n_uncertain=sum(o$primary_keep&o$cell_type%in%c('Unknown','Mixed','Myonuclei_unresolved')),fraction_uncertain=mean(o$cell_type[o$primary_keep]%in%c('Unknown','Mixed','Myonuclei_unresolved')),raw_counts_conserved=TRUE,membership_sha256=digest::digest(file=mp,algo='sha256'))
}
write.table(do.call(rbind,receipts),file.path(stage,'refined_membership_summary.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
