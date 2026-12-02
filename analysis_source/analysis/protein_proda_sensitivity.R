args<-commandArgs(TRUE);root<-args[1];out<-file.path(root,'results/protein')
# proDA initializes missing entries using rnorm. The historical RNG state was not recorded.
seed <- 1L
set.seed(seed)
suppressPackageStartupMessages(library(proDA));suppressPackageStartupMessages(library(jsonlite))
write_tsv<-function(x,f)write.table(x,f,sep='\t',quote=FALSE,row.names=FALSE,na='NA')
m<-read.delim(file.path(out,'sample_link_reused.tsv'));d<-read.delim(gzfile(file.path(out,'expanded_expression.tsv.gz')),check.names=FALSE);x<-as.matrix(d[,-1]);rownames(x)<-d[[1]]
ans<-list();info<-list()
for(fiber in c('I','II')){
 sm<-m[m$fiber==fiber,];sm$donor<-factor(sm$id);sm$post<-as.integer(sm$trial=='post');z<-x[,match(sm$sample_id,colnames(x)),drop=FALSE]
 design<-model.matrix(~donor+post,sm);stopifnot(qr(design)$rank==ncol(design))
 fit<-proDA(z,design=design,data_is_log_transformed=TRUE,verbose=TRUE)
 tt<-test_diff(fit,contrast='post',sort_by=NULL);tt$fiber<-fiber;tt$layer<-'expanded';ans[[fiber]]<-tt
 saveRDS(fit,file.path(out,paste0('proDA_',fiber,'_fit.rds')))
 info[[fiber]]<-list(replay_seed=seed, rng_kind=RNGkind(), version=as.character(packageVersion('proDA')),names=names(fit),design_columns=ncol(design),sample_n=nrow(design),description='Missing-aware dropout sensitivity on all expanded source protein groups, same legal donors, no imputation; donor + post; proDA package defaults')
}
write_tsv(do.call(rbind,ans),file.path(out,'proDA_training_sensitivity.tsv'));write_json(info,file.path(root,'reviews/protein/proDA_run_metadata.json'),auto_unbox=TRUE,pretty=TRUE)
