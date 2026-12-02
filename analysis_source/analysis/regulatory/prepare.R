atlas_excluded <- Sys.getenv("ATLAS_EXCLUDED_DONOR")
stopifnot(nzchar(atlas_excluded))
options(stringsAsFactors=FALSE,warn=1)
suppressPackageStartupMessages({library(edgeR);library(Matrix)})
args<-commandArgs(TRUE); root<-args[1]; src<-args[2]; sample_order<-read.delim(args[3]); stopifnot(!anyDuplicated(sample_order$pseudobulk_id))
scenario<-if (length(args)>=4) args[4] else 'union';stopifnot(scenario %in% c('union','design_filter'))
out<-file.path(root,'results/regulatory',scenario,'expression');dir.create(out,recursive=TRUE,showWarnings=FALSE)
f<-read.delim(file.path(src,'features.tsv'));m<-read.delim(file.path(src,'metadata_primary_review_refined.tsv'));x<-readMM(file.path(src,'raw_counts_primary_review_refined.mtx'));rownames(x)<-f$feature_id;colnames(x)<-m$pseudobulk_id
wt<-function(z,p)write.table(z,p,sep='\t',quote=FALSE,row.names=FALSE,na='NA')
types<-c('Endothelial','FAP','Immune','Pericyte','Satellite','Type_I','Type_IIA');summary<-list()
for(ct in types){
 k<-sample_order[sample_order$cell_type==ct,]; i<-match(k$pseudobulk_id,m$pseudobulk_id);stopifnot(!anyNA(i));s<-m[i,,drop=FALSE];stopifnot(identical(as.numeric(s$library_umi),as.numeric(k$library_umi)),all(s$cell_type==ct),!any(s$donor_id==atlas_excluded));stopifnot(all(s$pseudobulk_id%in%colnames(x)));xx<-as.matrix(x[,s$pseudobulk_id]);stopifnot(all(colSums(xx)==s$library_umi))
 design<-model.matrix(~factor(donor_id)+I(trained_status=='Trained'),s)
 designkeep<-filterByExpr(xx,design=design);oldkeep<-rowSums(cpm(xx)>=1)>=nrow(s)/2;keep<-if (scenario=='union') designkeep|oldkeep else designkeep
 y<-calcNormFactors(DGEList(xx[keep,,drop=FALSE]),method='TMM');ex<-cpm(y,log=TRUE,prior.count=2)
 ann<-f[match(rownames(ex),f$feature_id),];ann$mean_logCPM<-rowMeans(ex);good<-!is.na(ann$gene_symbol)&nzchar(ann$gene_symbol);ix<-order(-ann$mean_logCPM,ann$feature_id);ix<-ix[good[ix]];ix<-ix[!duplicated(ann$gene_symbol[ix])]
 wt(data.frame(gene_symbol=ann$gene_symbol[ix],ex[ix,,drop=FALSE],check.names=FALSE),gzfile(file.path(out,paste0(ct,'_expression.tsv.gz'))));wt(s,file.path(out,paste0(ct,'_samples.tsv')))
 wt(data.frame(f,old_CPM_filter=oldkeep,design_filterByExpr=designkeep,union_keep=designkeep|oldkeep),file.path(out,paste0(ct,'_filter_ledger.tsv')))
 ann$selected<-seq_len(nrow(ann))%in%ix;wt(ann,file.path(out,paste0(ct,'_symbol_mapping.tsv')))
 summary[[ct]]<-data.frame(cell_type=ct,n_pairs=nrow(s)/2,raw_features=nrow(xx),old_retained=sum(oldkeep),open_retained=sum(keep),newly_retained=sum(keep&!oldkeep),newly_omitted=sum(!keep&oldkeep),unique_symbols=length(ix),design_rank=qr(design)$rank)
 cat(ct,nrow(s)/2,sum(keep),length(ix),'\n')
}
wt(do.call(rbind,summary),file.path(out,'filter_summary.tsv'));capture.output(sessionInfo(),file=file.path(root,'logs/regulatory',scenario,'preparation_sessionInfo.txt'))
