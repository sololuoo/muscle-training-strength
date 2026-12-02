atlas_excluded <- Sys.getenv("ATLAS_EXCLUDED_DONOR")
stopifnot(nzchar(atlas_excluded))
#!/usr/bin/env Rscript
options(stringsAsFactors=FALSE, warn=1)
suppressPackageStartupMessages({library(edgeR); library(limma); library(Matrix)})
args <- commandArgs(TRUE)
root <- args[1]
inp <- args[2]

out <- file.path(root,'results/discovery'); dir.create(out,recursive=TRUE,showWarnings=FALSE)
metaout <- file.path(root,'metadata'); dir.create(metaout,recursive=TRUE,showWarnings=FALSE)
write_tsv <- function(x,p) write.table(x,p,sep='\t',row.names=FALSE,quote=FALSE,na='NA')
read_tsv <- function(p) read.delim(p,check.names=FALSE)
features <- read_tsv(file.path(inp,'features.tsv'))
family <- read_tsv(args[3])
capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))
versions <- data.frame(package=c('R','edgeR','limma','Matrix'),version=c(as.character(getRversion()),sapply(c('edgeR','limma','Matrix'),function(p)as.character(packageVersion(p)))))
write_tsv(versions,file.path(out,'package_versions.tsv'))
input_paths <- c(file.path(inp,'features.tsv'),args[3])
load_layer <- function(scenario, soup=FALSE){
  mp <- file.path(inp,paste0(if(soup)'soupx_estimated_metadata_' else 'metadata_',scenario,'.tsv'))
  xp <- file.path(inp,paste0(if(soup)'soupx_estimated_sensitivity_' else 'raw_counts_',scenario,'.mtx'))
  input_paths <<- unique(c(input_paths,mp,xp))
  m <- read_tsv(mp); x <- as.matrix(readMM(xp))
  stopifnot(nrow(x)==nrow(features),ncol(x)==nrow(m),all(is.finite(x)),all(x>=0),!anyDuplicated(m$pseudobulk_id))
  if(!soup) stopifnot(all(x==floor(x)),all(colSums(x)==m$library_umi))
  rownames(x)<-features$feature_id;colnames(x)<-m$pseudobulk_id
  list(x=x,m=m)
}
main <- load_layer('primary_review_refined')
get_pair <- function(layer,type,donors=NULL){
  m <- layer$m
  ok <- m$cell_type==type & m$n_nuclei>=30 & m$library_umi>=10000
  if(!is.null(donors)) ok <- ok & m$donor_id %in% donors
  m<-m[ok,,drop=FALSE]
  good<-names(which(table(m$donor_id)==2))
  m<-m[m$donor_id %in% good,,drop=FALSE]
  m<-m[order(m$donor_id,match(m$trained_status,c('Untrained','Trained'))),,drop=FALSE]
  stopifnot(all(table(m$donor_id,m$trained_status)==1))
  m$donor<-factor(m$donor_id);m$trained<-as.integer(m$trained_status=='Trained')
  x<-layer$x[,match(m$pseudobulk_id,colnames(layer$x)),drop=FALSE]
  list(x=x,m=m)
}
fit_counts <- function(pair,keep=NULL){
  x<-pair$x;m<-pair$m;n<-length(unique(m$donor_id))
  if(is.null(keep))keep<-rowSums(cpm(x)>=1)>=n
  design<-model.matrix(~donor+trained,m);rownames(design)<-m$pseudobulk_id
  stopifnot(qr(design)$rank==ncol(design),nrow(design)>ncol(design),n>=3)
  y<-DGEList(x[keep,,drop=FALSE]);y<-calcNormFactors(y,method='TMM')
  y<-estimateDisp(y,design,robust=TRUE)
  fit<-glmQLFit(y,design,robust=TRUE)
  test<-glmQLFTest(fit,coef='trained')
  tab<-test$table;tab$feature_id<-rownames(tab);tab$BH_within<-p.adjust(tab$PValue,'BH')
  tab$gene_symbol<-features$gene_symbol[match(tab$feature_id,features$feature_id)]
  list(y=y,design=design,fit=fit,tab=tab,keep=keep,m=m)
}
allres<-list();summaryrows<-list();modelrows<-list();mainobjs<-list()
for(type in c('Type_I','Type_IIA')){
  cat('PRIMARY',type,format(Sys.time()),'\n')
  donors<-strsplit(family$donor_ids[family$cell_type==type],';',fixed=TRUE)[[1]]
  p<-get_pair(main,type,donors);stopifnot(setequal(p$m$donor_id,donors),ncol(p$x)==2*length(donors),!(atlas_excluded%in%p$m$donor_id))
  z<-fit_counts(p);z$tab$cell_type<-type
  v<-voom(z$y,z$design,plot=FALSE);vf<-eBayes(lmFit(v,z$design),robust=TRUE)
  vt<-topTable(vf,coef='trained',number=Inf,sort.by='none',confint=.95)
  z$tab$voom_logFC<-vt[z$tab$feature_id,'logFC'];z$tab$voom_CI_L<-vt[z$tab$feature_id,'CI.L'];z$tab$voom_CI_R<-vt[z$tab$feature_id,'CI.R']
  z$tab$voom_PValue<-vt[z$tab$feature_id,'P.Value'];z$tab$voom_BH<-vt[z$tab$feature_id,'adj.P.Val']
  # CI columns are explicitly limma-voom sensitivity CIs, not edgeR QL intervals.
  normlib<-z$y$samples$lib.size*z$y$samples$norm.factors
  sm<-p$m;sm$filtered_library_size<-z$y$samples$lib.size;sm$TMM_factor<-z$y$samples$norm.factors;sm$effective_library_size<-normlib
  write_tsv(sm,file.path(metaout,paste0('discovery_',type,'_samples.tsv')))
  fstat<-data.frame(features,CPM1_n_samples=rowSums(cpm(p$x)>=1),filter_min_samples=length(donors),tested=z$keep)
  write_tsv(fstat,file.path(out,paste0(type,'_filter_ledger.tsv')))
  write_tsv(data.frame(pseudobulk_id=rownames(z$design),z$design),file.path(out,paste0(type,'_design.tsv')))
  lcpm<-cpm(z$y,log=TRUE,prior.count=2)
  write_tsv(data.frame(feature_id=rownames(lcpm),lcpm,check.names=FALSE),file.path(out,paste0(type,'_logCPM.tsv')))
  pc<-prcomp(t(lcpm),center=TRUE,scale.=FALSE)
  write_tsv(data.frame(pseudobulk_id=rownames(pc$x),PC1=pc$x[,1],PC2=pc$x[,2],PC1_variance=pc$sdev[1]^2/sum(pc$sdev^2),PC2_variance=pc$sdev[2]^2/sum(pc$sdev^2)),file.path(out,paste0(type,'_PCA.tsv')))
  dp<-sapply(donors,function(d)lcpm[,p$m$donor_id==d & p$m$trained==1]-lcpm[,p$m$donor_id==d & p$m$trained==0])
  write_tsv(data.frame(feature_id=rownames(dp),dp,check.names=FALSE),file.path(out,paste0(type,'_paired_logCPM_differences.tsv')))
  # Leave-one-donor diagnostics hold the main feature universe fixed and do not require p-value stability.
  loo<-lapply(donors,function(d){cat('LOO',type,d,'\n');sel<-p$m$donor_id!=d;mp<-droplevels(p$m[sel,]);mp$donor<-factor(mp$donor_id);zz<-fit_counts(list(x=p$x[,sel],m=mp),z$keep);data.frame(feature_id=zz$tab$feature_id,excluded_donor=d,logFC=zz$tab$logFC)})
  loo<-do.call(rbind,loo);write_tsv(loo,file.path(out,paste0(type,'_LODO_effects.tsv')))
  lr<-reshape(loo,direction='wide',idvar='feature_id',timevar='excluded_donor');lm<-as.matrix(lr[,-1]);idx<-match(z$tab$feature_id,lr$feature_id);lm<-lm[idx,,drop=FALSE]
  z$tab$LODO_same_sign_fraction<-rowMeans(sign(lm)==sign(z$tab$logFC))
  z$tab$LODO_logFC_min<-apply(lm,1,min);z$tab$LODO_logFC_max<-apply(lm,1,max)
  # Secondary disease-by-training interaction, disease main effect absorbed by donor.
  dm<-z$m;dm$trained_T2D<-dm$trained*as.integer(dm$disease_group=='T2D')
  des2<-model.matrix(~donor+trained+trained_T2D,dm)
  if(qr(des2)$rank==ncol(des2)){
    dy<-estimateDisp(z$y,des2,robust=TRUE);dfit<-glmQLFit(dy,des2,robust=TRUE);dt<-glmQLFTest(dfit,coef='trained_T2D')$table
    dt$feature_id<-rownames(dt);dt$BH_interaction<-p.adjust(dt$PValue,'BH');write_tsv(dt,file.path(out,paste0(type,'_disease_interaction_exploratory.tsv')))
  }
  z$voom<-v;z$voomfit<-vf
  saveRDS(z,file.path(out,paste0(type,'_model.rds')))
  mainobjs[[type]]<-z;allres[[type]]<-z$tab
  summaryrows[[type]]<-data.frame(type=type,donors=length(donors),samples=ncol(p$x),features_total=nrow(p$x),genes_tested=nrow(z$tab),BH05=sum(z$tab$BH_within<.05),up=sum(z$tab$BH_within<.05 & z$tab$logFC>0),down=sum(z$tab$BH_within<.05 & z$tab$logFC<0),voom_BH05=sum(z$tab$voom_BH<.05),residual_df=nrow(z$design)-ncol(z$design))
}
combined<-do.call(rbind,allres);combined$BH_across_gene_type<-p.adjust(combined$PValue,'BH')
write_tsv(combined,file.path(out,'primary_all_gene_results.tsv'))
for(type in names(allres))write_tsv(combined[combined$cell_type==type,],file.path(out,paste0(type,'primary_all_gene_results.tsv')))
write_tsv(do.call(rbind,summaryrows),file.path(out,'primary_summary.tsv'))
# Candidate definitions depend exclusively on discovery and are saved before external result inspection.
candidates<-combined[combined$BH_within<.05,c('cell_type','feature_id','gene_symbol','logFC','PValue','BH_within','BH_across_gene_type')]
write_tsv(candidates,file.path(metaout,'discovery_RNA_candidates.tsv'))
writeLines(paste('Candidate selection saved UTC:',format(Sys.time(),tz='UTC',usetz=TRUE)),file.path(metaout,'discovery_candidate_timestamp.txt'))
sensspec<-list(soupx=list(s='primary_review_refined',soup=TRUE),strict=list(s='strict_review_refined',soup=FALSE),no_doublet_exclusion=list(s='no_doublet_exclusion_review_refined',soup=FALSE),include19=list(s='primary_review_refined',soup=FALSE))
senssum<-list()
for(sn in names(sensspec)){
  spec<-sensspec[[sn]];lay<-if(sn=='include19') main else load_layer(spec$s,spec$soup)
  for(type in names(mainobjs)){
    z<-mainobjs[[type]];donors<-if(sn=='include19')NULL else unique(z$m$donor_id)
    p<-get_pair(lay,type,donors)
    # Any include19 gain must meet the existing pair technical gates, not be added by result.
    zz<-fit_counts(p,z$keep);t<-zz$tab;t$cell_type<-type;t$scenario<-sn
    t$primary_logFC<-z$tab$logFC[match(t$feature_id,z$tab$feature_id)]
    write_tsv(t,file.path(out,paste0(type,'_',sn,'_sensitivity.tsv')))
    write_tsv(p$m,file.path(metaout,paste0('discovery_',type,'_',sn,'_samples.tsv')))
    senssum[[paste(type,sn)]]<-data.frame(type=type,scenario=sn,donors=length(unique(p$m$donor_id)),genes=nrow(t),BH05=sum(t$BH_within<.05),effect_spearman=cor(t$logFC,t$primary_logFC,method='spearman'),same_sign=mean(sign(t$logFC)==sign(t$primary_logFC)))
  }
}
write_tsv(do.call(rbind,senssum),file.path(out,'sensitivity_summary.tsv'))
writeLines(input_paths,file.path(metaout,'discovery_input_paths.txt'))
capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))
cat('DISCOVERY_COMPLETE',format(Sys.time()),'\n')
