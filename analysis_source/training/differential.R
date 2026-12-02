#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(edgeR);library(limma);library(jsonlite)})
options(stringsAsFactors=FALSE)
args <- commandArgs(TRUE)
ROOT <- normalizePath(args[1],mustWork=TRUE)
SRC <- file.path(ROOT,"input")
OUT <- file.path(ROOT,'results/replication')
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
write_tsv <- function(x,p) write.table(x,p,sep='\t',row.names=FALSE,quote=FALSE,na='NA')
assets <- fromJSON(file.path(SRC,'training_assets_manifest.json'))$assets
summaries <- list()
audits <- list()
for (i in seq_len(nrow(assets))) {
 a<-assets[i,]; b<-a$block_id; if(length(args)>1 && b!=args[2]) next; od<-file.path(OUT,b)
 dir.create(od,recursive=TRUE,showWarnings=FALSE)
 if(file.exists(file.path(od,'COMPLETE.json'))) stop('Nonempty complete output: ',b)
 cat('START',b,format(Sys.time()),'\n')
 for (k in c('matrix','feature','sample')) {
   pathcol<-if(k=='sample') 'sample_sheet_path' else paste0(k,'_path')
   p<-a[[pathcol]]; observed<-strsplit(system2('sha256sum',shQuote(p),stdout=TRUE),' +')[[1]][1]
   stopifnot(identical(observed,a[[paste0(k,'_sha256')]]))
 }
 m<-read.delim(gzfile(a$matrix_path),check.names=FALSE)
 f<-read.delim(a$feature_path,check.names=FALSE)
 s<-read.delim(a$sample_sheet_path,check.names=FALSE)
 stopifnot(!anyDuplicated(m[[1]]),!anyDuplicated(s$sample_id),setequal(colnames(m)[-1],s$sample_id))
 x<-as.matrix(m[,-1]); storage.mode(x)<-'double'; rownames(x)<-m[[1]]
 x<-x[,s$sample_id,drop=FALSE]
 stopifnot(all(is.finite(x)),identical(f$feature_id,rownames(x)))
 s$donor<-factor(s$donor_id);s$post<-as.integer(s$timepoint=='post')
 stopifnot(all(table(s$donor,s$post)==1),nlevels(s$donor)==a$RNA_donors)
 design<-model.matrix(~donor+post,s);stopifnot(qr(design)$rank==ncol(design))
 coef<-ncol(design);iscount<-a$scale!='array_log2_RMA'
 write_tsv(s,file.path(od,'samples.tsv'))
 write_tsv(data.frame(sample_id=s$sample_id,design,check.names=FALSE),file.path(od,'design.tsv'))
 if(iscount) {
   stopifnot(all(x>=0));d0<-DGEList(x)
   keep<-rowSums(cpm(d0)>=1)>=nlevels(s$donor)
   write_tsv(data.frame(feature_id=rownames(x),keep=keep,CPM1_samples=rowSums(cpm(d0)>=1)),file.path(od,'filter_ledger.tsv'))
   d<-calcNormFactors(d0[keep,,keep.lib.sizes=FALSE],method='TMM')
   d<-estimateDisp(d,design,robust=TRUE)
   fit<-glmQLFit(d,design,robust=TRUE);test<-glmQLFTest(fit,coef=coef)
   tt<-topTags(test,n=Inf,sort.by='none')$table
   r<-data.frame(feature_id=rownames(tt),log2FC=tt$logFC,mean_logCPM=tt$logCPM,statistic=tt$F,PValue=tt$PValue,BH=tt$FDR)
   v<-voom(d,design,plot=FALSE)
   lf<-eBayes(lmFit(v,design),robust=TRUE)
   se<-lf$stdev.unscaled[,coef]*sqrt(lf$s2.post);crit<-qt(.975,lf$df.total)
   r$sensitivity_voom_log2FC<-lf$coefficients[,coef]
   r$sensitivity_voom_SE<-se;r$sensitivity_voom_CI_low<-lf$coefficients[,coef]-crit*se
   r$sensitivity_voom_CI_high<-lf$coefficients[,coef]+crit*se
   r$sensitivity_voom_PValue<-lf$p.value[,coef];r$sensitivity_voom_BH<-p.adjust(lf$p.value[,coef],'BH')
   expr<-cpm(d,log=TRUE,prior.count=2)
   qc<-data.frame(sample_id=s$sample_id,raw_library_size=colSums(x),tested_library_size=d$samples$lib.size,TMM=d$samples$norm.factors,detected=rowSums(t(x>0)))
   method<-'edgeR robust QL; paired donor+post; voom moderated CI is sensitivity, not QL CI'
 } else {
   keep<-apply(x,1,var)>0
   write_tsv(data.frame(feature_id=rownames(x),keep=keep),file.path(od,'filter_ledger.tsv'))
   expr<-x[keep,,drop=FALSE];lf<-eBayes(lmFit(expr,design),trend=TRUE,robust=TRUE)
   se<-lf$stdev.unscaled[,coef]*sqrt(lf$s2.post);crit<-qt(.975,lf$df.total)
   r<-data.frame(feature_id=rownames(expr),log2FC=lf$coefficients[,coef],mean_expression=rowMeans(expr),statistic=lf$t[,coef],PValue=lf$p.value[,coef],BH=p.adjust(lf$p.value[,coef],'BH'),SE=se,CI_low=lf$coefficients[,coef]-crit*se,CI_high=lf$coefficients[,coef]+crit*se)
   qc<-data.frame(sample_id=s$sample_id,median_log2=apply(x,2,median),IQR_log2=apply(x,2,IQR))
   method<-'limma robust trend eBayes; paired donor+post; source normalized RMA log2'
   v<-expr;d<-NULL;fit<-NULL
 }
 ann<-f[match(r$feature_id,f$feature_id),setdiff(names(f),'feature_id'),drop=FALSE]
 r<-cbind(r,ann)
 r$block_id<-b;r$n_pairs<-nlevels(s$donor)
 write_tsv(r,file.path(od,'all_features_DE.tsv'))
 write_tsv(qc,file.path(od,'sample_QC.tsv'))
 write_tsv(data.frame(feature_id=rownames(expr),expr,check.names=FALSE),gzfile(file.path(od,'analysis_expression.tsv.gz')))
 # Paired descriptive effects and leave-one-donor means: diagnostics, not new significance tests.
 donors<-levels(s$donor);delta<-sapply(donors,function(z) expr[,s$donor==z & s$post==1]-expr[,s$donor==z & s$post==0])
 loo<-(rowSums(delta)-delta)/(ncol(delta)-1)
 diag<-data.frame(feature_id=rownames(expr),paired_mean_log2=rowMeans(delta),paired_SD_log2=apply(delta,1,sd),LOO_min=apply(loo,1,min),LOO_max=apply(loo,1,max),LOO_same_direction=rowMeans(sign(loo)==sign(rowMeans(delta))))
 write_tsv(diag,file.path(od,'donor_influence.tsv'))
 write_tsv(data.frame(feature_id=rownames(delta),delta,check.names=FALSE),gzfile(file.path(od,'paired_deltas.tsv.gz')))
 pc<-prcomp(t(expr),center=TRUE,scale.=FALSE)
 write_tsv(data.frame(sample_id=s$sample_id,PC1=pc$x[,1],PC2=pc$x[,2],donor=s$donor_id,timepoint=s$timepoint),file.path(od,'PCA.tsv'))
 saveRDS(list(block=b,expression=expr,v=v,dge=d,design=design,coef=coef,annotation=f[keep,,drop=FALSE],samples=s,limma_fit=lf,edgeR_fit=fit),file.path(od,'model_objects.rds'),compress='gzip')
 mappingok<-!is.na(r$gene_id)&nzchar(r$gene_id)
 if('mapping_admissible'%in%names(r))mappingok<-mappingok & r$mapping_admissible
 summary<-data.frame(block_id=b,n_pairs=nlevels(s$donor),input_features=nrow(x),tested_features=nrow(r),mapped_features=sum(mappingok),BH05=sum(r$BH<.05),up_BH05=sum(r$BH<.05&r$log2FC>0),down_BH05=sum(r$BH<.05&r$log2FC<0),raw_P05=sum(r$PValue<.05),minimum_P=min(r$PValue),minimum_BH=min(r$BH),df_residual=nrow(design)-ncol(design),method=method)
 summaries[[b]]<-summary
 audit<-list(block=b,status='COMPLETE',method=method,contrast='post-pre',same_trial_strata_not_independent=TRUE,force_read=FALSE,integer_values=all(x==round(x)),source_sha_verified=TRUE,design_rank=qr(design)$rank,n_design_columns=ncol(design),summary=summary)
 write_json(audit,file.path(od,'COMPLETE.json'),auto_unbox=TRUE,pretty=TRUE)
 cat('COMPLETE',b,'BH05',summary$BH05,'\n')
}
write_tsv(do.call(rbind,summaries),file.path(OUT,paste0(args[2],'_replication_summary.tsv')))
capture.output(sessionInfo(),file=file.path(OUT,paste0(args[2],'_sessionInfo.txt')))
