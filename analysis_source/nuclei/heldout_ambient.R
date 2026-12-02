args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)>=2L);stage<-normalizePath(args[[1]],mustWork=TRUE)
suppressPackageStartupMessages({library(Matrix);library(DropletUtils)})
md<-read.delim(file.path(stage,'sample_sheet.tsv'))
for(sid in args[-1]){
 p<-md$h5_path[md$sample_id==sid];out<-file.path(stage,'samples',sid);dir.create(out,showWarnings=FALSE,recursive=TRUE);stopifnot(file.exists(p))
 x<-new('dgCMatrix',x=as.numeric(rhdf5::h5read(p,'matrix/data')),i=as.integer(rhdf5::h5read(p,'matrix/indices')),p=as.integer(rhdf5::h5read(p,'matrix/indptr')),Dim=as.integer(rhdf5::h5read(p,'matrix/shape')))
 total<-colSums(x);set.seed(20261101L);pool<-which(total>0 & total<=100);heldout<-sample(pool,min(2000L,length(pool)%/%10L));train<-setdiff(pool,heldout);ix<-c(train,heldout);ntrain<-length(train)
 for(model in c('DM','Multinomial')){

  z<-testEmptyDrops(x[,ix,drop=FALSE],known.empty=seq_len(ntrain),niters=2000L,alpha=if(model=='DM')NULL else Inf,round=FALSE,BPPARAM=BiocParallel::MulticoreParam(2L));v<-z$PValue[-seq_len(ntrain)]
  write.table(data.frame(sample_id=sid,model=model,total_umi=total[ix[-seq_len(ntrain)]],pvalue=v),file.path(out,paste0('heldout_ambient_model_pvalues_',model,'.tsv')),sep='\t',row.names=FALSE,quote=FALSE)
  write.table(data.frame(sample_id=sid,n_profile_training=ntrain,n_ambient_holdout=length(v),niters=2000,model=model,alpha=S4Vectors::metadata(z)$alpha,tail_p_below_01=mean(v<.01,na.rm=TRUE),tail_p_below_05=mean(v<.05,na.rm=TRUE)),file.path(out,paste0('ambient_model_diagnostic_',model,'.tsv')),sep='\t',row.names=FALSE,quote=FALSE)
 }
}
