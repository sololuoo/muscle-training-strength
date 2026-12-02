# Technical subtype coexpression audit and separate broad-lineage original-count PB.
args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)>=1L);stage<-normalizePath(args[[1]],mustWork=TRUE)
suppressPackageStartupMessages(library(Matrix))
md<-read.delim(file.path(stage,'sample_sheet.tsv'));sids<-if(length(args)>1)args[-1] else md$sample_id
for(sid in sids){
 out<-file.path(stage,'samples',sid);p<-file.path(out,'raw_counts_qc_candidate_object.rds');if(!file.exists(p)||!file.exists(file.path(out,'sample_complete.tsv')))next
 if(file.exists(file.path(out,'primary_singlet_cluster_annotation_evidence.tsv'))&&file.exists(file.path(out,'pseudobulk_metadata_primary_broad.tsv')))next
 a<-readRDS(p);o<-a$obs;x<-a$counts;symbols<-a$features$gene_symbol;adjp<-file.path(out,'soupx_adjusted_counts_sensitivity.rds');adj<-if(file.exists(adjp))readRDS(adjp)else NULL
 slow<-which(symbols%in%c('MYH7','ATP2A2','TNNI1','TNNT1','MYL2','MYL3'));fast<-which(symbols%in%c('MYH1','MYH2','ATP2A1','TNNI2','TNNT3','MYLPF'))
 score<-function(z){sz<-log1p(t(t(z)/pmax(Matrix::colSums(z),1))*10000);data.frame(slow_genes_detected=Matrix::colSums(z[slow,,drop=FALSE]>0),fast_genes_detected=Matrix::colSums(z[fast,,drop=FALSE]>0),slow_score=Matrix::colMeans(sz[slow,,drop=FALSE]),fast_score=Matrix::colMeans(sz[fast,,drop=FALSE]),MYH7_umi=as.numeric(Matrix::colSums(z[symbols=='MYH7',,drop=FALSE])),MYH2_umi=as.numeric(Matrix::colSums(z[symbols=='MYH2',,drop=FALSE])),MYH1_umi=as.numeric(Matrix::colSums(z[symbols=='MYH1',,drop=FALSE])))}
 raw<-score(x);names(raw)<-paste0('raw_',names(raw));v<-cbind(o[,c('sample_id','barcode','cluster','cell_type','broad_type','primary_keep','doublet_class')],raw)
 if(!is.null(adj)){zz<-score(adj);names(zz)<-paste0('soupx_',names(zz));v<-cbind(v,zz)}
 write.table(v,gzfile(file.path(out,'per_nucleus_slow_fast_annotation_diagnostic.tsv.gz')),sep='\t',row.names=FALSE,quote=FALSE)
 if(!is.null(adj)){summary<-do.call(rbind,lapply(split(which(o$primary_keep),o$cluster[o$primary_keep]),function(j)data.frame(sample_id=sid,cluster=o$cluster[j[1]],cell_type=o$cell_type[j[1]],n_nuclei=length(j),fraction_slow3=mean(v$soupx_slow_genes_detected[j]>=3),fraction_fast3=mean(v$soupx_fast_genes_detected[j]>=3),fraction_both3=mean(v$soupx_slow_genes_detected[j]>=3 & v$soupx_fast_genes_detected[j]>=3),fraction_dual_MYH7_MYH2=mean(v$soupx_MYH7_umi[j]>0 & v$soupx_MYH2_umi[j]>0))))
 write.table(summary,file.path(out,'cluster_slow_fast_annotation_summary.tsv'),sep='\t',row.names=FALSE,quote=FALSE)}
 # Final PB membership evidence excludes predicted doublets; representation evidence is retained separately.
 source(file.path(Sys.getenv('NUCLEI_CODE_DIR'),'annotate.R'))
 cfg<-read.delim(file.path(Sys.getenv('NUCLEI_CODE_DIR'),'config/qc_parameters.tsv'));pars<-setNames(cfg$value,cfg$key);npar<-function(k)as.numeric(pars[[k]])
 keep<-o$primary_keep;annotation_counts<-if(!is.null(adj))adj else x
 aa<-qc_annotation(annotation_counts[,keep,drop=FALSE],o$cluster[keep],symbols,a$features$feature_id,sid,npar)
 write.table(aa$evidence,file.path(out,'primary_singlet_cluster_annotation_evidence.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
 for(cl in names(aa$details))write.table(aa$details[[cl]],file.path(out,paste0('cluster_',cl,'_primary_singlet_marker_evidence.tsv')),sep='\t',row.names=FALSE,quote=FALSE)
 labels<-sort(unique(o$broad_type[o$primary_keep]));z<-sapply(labels,function(ct)Matrix::rowSums(x[,o$primary_keep&o$broad_type==ct,drop=FALSE]));rownames(z)<-a$features$feature_id;colnames(z)<-labels;stopifnot(sum(z)==sum(x[,o$primary_keep,drop=FALSE]))
 saveRDS(Matrix(z,sparse=TRUE),file.path(out,'pseudobulk_raw_primary_broad.rds'),compress=FALSE)
 m<-data.frame(qc_version='v3',knee_status=o$knee_status[1],n_cellcalling_limited_uncertain_remaining=o$cellcalling_limited_uncertain_remaining[1],sample_id=sid,donor_id=o$donor_id[1],leg=o$leg[1],trained_status=o$trained_status[1],disease_group=o$disease_group[1],scenario='primary_broad',annotation_level='broad_lineage_separate_matrix',cell_type=labels,n_nuclei=vapply(labels,function(ct)sum(o$primary_keep&o$broad_type==ct),integer(1)),library_umi=as.numeric(colSums(z)),detected_genes=as.integer(colSums(z>0)),fraction_ambient_provisional_pass=vapply(labels,function(ct)mean(o$ambient_status[o$primary_keep & o$broad_type==ct]=='provisional_pass_pending_manual_review'),numeric(1)),annotation_status='manual_review_pending')
 write.table(m,file.path(out,'pseudobulk_metadata_primary_broad.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
 # Bind manual decisions to this exact final-singlet evidence generation, not sample/type names alone.
 files<-sort(c(file.path(out,'primary_singlet_cluster_annotation_evidence.tsv'),list.files(out,pattern='^cluster_.*_primary_singlet_marker_evidence[.]tsv$',full.names=TRUE),file.path(out,'nuclear_knee_stability.tsv'),file.path(out,'cellcalling_thresholds.tsv')))
 evm<-data.frame(qc_version='v3',sample_id=sid,evidence_path=substring(files,nchar(stage)+2),sha256=vapply(files,function(f)digest::digest(file=f,algo='sha256'),character(1)))
 write.table(evm,file.path(out,'annotation_evidence_manifest.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
 writeLines(digest::digest(file=file.path(out,'annotation_evidence_manifest.tsv'),algo='sha256'),file.path(out,'annotation_evidence_bundle_sha256.txt'))
}
