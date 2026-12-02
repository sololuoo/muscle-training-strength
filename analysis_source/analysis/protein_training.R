args<-commandArgs(TRUE); root<-args[1]; out<-file.path(root,'results/protein')
suppressPackageStartupMessages(library(limma));suppressPackageStartupMessages(library(jsonlite))
write_tsv<-function(x,f)write.table(x,f,sep='\t',quote=FALSE,row.names=FALSE,na='NA')
read_x<-function(layer,fiber,kind){d<-read.delim(gzfile(file.path(out,paste0(layer,'_',fiber,'_',kind,'.tsv.gz'))),check.names=FALSE);x<-as.matrix(d[,-1]);rownames(x)<-d[[1]];x}
capture.output(sessionInfo(),file=file.path(root,'logs/protein/R_sessionInfo.txt'))
res<-list();layers<-strsplit(Sys.getenv('PROTEIN_LAYERS','expanded,author'),',')[[1]]
for(layer in layers){
 a<-read_x(layer,'I','delta');b<-read_x(layer,'II','delta')
 for(contrast in c('I','II','II_minus_I')){
  x<-switch(contrast,I=a,II=b,II_minus_I=b-a);n<-rowSums(is.finite(x));ok<-n>=2
  z<-data.frame(layer=layer,contrast=contrast,feature_id=rownames(x),n=n,logFC=NA_real_,CI_low=NA_real_,CI_high=NA_real_,SE=NA_real_,t=NA_real_,PValue=NA_real_,status=ifelse(ok,'estimated','not_enough_pairs_for_variance'))
  design<-matrix(1,ncol(x),1,dimnames=list(colnames(x),'mean_delta'))
  fit<-lmFit(x[ok,,drop=FALSE],design)
  # Mean-variance moderation uses abundance, never mean training change.
  abundance<-if(contrast=='II_minus_I')cbind(read_x(layer,'I','pre'),read_x(layer,'I','post'),read_x(layer,'II','pre'),read_x(layer,'II','post'))else cbind(read_x(layer,contrast,'pre'),read_x(layer,contrast,'post'))
  fit$Amean<-rowMeans(abundance[ok,,drop=FALSE],na.rm=TRUE)
  fit<-eBayes(fit,robust=TRUE,trend=TRUE)
  se<-fit$stdev.unscaled[,1]*sqrt(fit$s2.post);crit<-qt(.975,fit$df.total)
  z$logFC[ok]<-fit$coefficients[,1];z$SE[ok]<-se;z$t[ok]<-fit$t[,1];z$PValue[ok]<-fit$p.value[,1];z$CI_low[ok]<-z$logFC[ok]-crit*se;z$CI_high[ok]<-z$logFC[ok]+crit*se
  z$BH_within<-p.adjust(replace(z$PValue,is.na(z$PValue),1),'BH');res[[paste(layer,contrast)]]<-z
  saveRDS(fit,file.path(out,paste0(layer,'_',contrast,'_limma_fit.rds')))
  cat(layer,contrast,nrow(z),sum(ok),sum(z$BH_within<.05),'\n')
 }
}
d<-do.call(rbind,res);d$BH_I_II<-NA_real_
for(layer in unique(d$layer)){i<-d$layer==layer&d$contrast%in%c('I','II');d$BH_I_II[i]<-p.adjust(replace(d$PValue[i],is.na(d$PValue[i]),1),'BH')}
write_tsv(d,file.path(out,Sys.getenv('PROTEIN_OUTPUT_SUBDIR',''),'training_all.tsv'))
write_tsv(data.frame(package='limma',version=as.character(packageVersion('limma')),library=system.file(package='limma'),R=R.version.string),file.path(root,'logs/protein/training_environment.tsv'))
