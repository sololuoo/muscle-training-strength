#!/usr/bin/env Rscript
options(stringsAsFactors=FALSE,warn=1)
suppressPackageStartupMessages({library(edgeR);library(limma)})
root<-commandArgs(TRUE)[1]; inp<-file.path(root,'results/pseudobulk');out<-file.path(root,'results/statistics');dir.create(out,recursive=TRUE,showWarnings=FALSE)
wr<-function(x,n)write.table(x,file.path(out,n),sep='\t',row.names=FALSE,quote=FALSE,na='NA')
# Interface: counts.tsv first columns feature_id,gene_symbol then sample IDs;
# samples.tsv columns sample_id,donor_id,time,region,scenario (primary/qc_sensitivity).
meta<-read.delim(file.path(inp,'samples.tsv'),check.names=FALSE)
ct<-read.delim(file.path(inp,'counts.tsv'),check.names=FALSE)
stopifnot(all(c('feature_id','gene_symbol')%in%names(ct)),!anyDuplicated(ct$feature_id),!anyDuplicated(meta$sample_id))
x<-as.matrix(ct[,meta$sample_id,drop=FALSE]);storage.mode(x)<-'numeric';rownames(x)<-ct$feature_id
stopifnot(all(is.finite(x)),all(x>=0),all(x==round(x)))
base<-commandArgs(TRUE)[2]
libs<-c(Hallmark='h.all.v2025.1.Hs.symbols.gmt',Reactome='c2.cp.reactome.v2025.1.Hs.symbols.gmt')
gmt<-lapply(libs,function(f){a<-strsplit(readLines(file.path(base,f)),'\t');setNames(lapply(a,function(z)unique(z[-c(1,2)])),vapply(a,`[`,character(1),1))})
genes<-list();cams<-list();means<-list();deltas<-list();loos<-list();coverage<-list();status<-list()
for(sc in unique(meta$scenario))for(reg in unique(meta$region[meta$scenario==sc])){
 tag<-paste(sc,reg,sep='__'); m<-meta[meta$scenario==sc & meta$region==reg,,drop=FALSE]
 stopifnot(all(m$time%in%c('PRE','POST')),!anyDuplicated(paste(m$donor_id,m$time)))
 pair<-names(which(table(m$donor_id)==2));m<-m[m$donor_id%in%pair,,drop=FALSE];m<-m[order(m$donor_id,m$time),,drop=FALSE]
 if(nrow(m)<4){status[[tag]]<-data.frame(scenario=sc,region=reg,n_pairs=length(pair),status='not_estimable_no_residual_df');next}
 m$donor_id<-factor(m$donor_id);m$time<-factor(m$time,levels=c('PRE','POST'));design<-model.matrix(~donor_id+time,m)
 stopifnot(qr(design)$rank==ncol(design),nrow(design)>ncol(design));coef<-match('timePOST',colnames(design))
 yy<-DGEList(x[,m$sample_id,drop=FALSE]);keep<-filterByExpr(yy,design=design);wr(data.frame(feature_id=rownames(yy),kept=keep),paste0(tag,'_filter_mask.tsv'));y<-calcNormFactors(yy[keep,,keep.lib.sizes=FALSE]);y<-estimateDisp(y,design,robust=TRUE);fit<-glmQLFit(y,design,robust=TRUE);test<-glmQLFTest(fit,coef=coef)
 tab<-topTags(test,n=Inf,sort.by='none')$table;tab$feature_id<-rownames(tab);tab$gene_symbol<-ct$gene_symbol[match(tab$feature_id,ct$feature_id)];tab$scenario<-sc;tab$region<-reg;tab$n_pairs<-length(pair);tab$BH<-p.adjust(tab$PValue,'BH');genes[[tag]]<-tab
 v<-voom(y,design,plot=FALSE);md<-plotMDS(y,plot=FALSE);wr(data.frame(sample_id=m$sample_id,donor_id=m$donor_id,time=m$time,MDS1=md$x,MDS2=md$y),paste0(tag,'_MDS.tsv'));saveRDS(list(y=y,fit=fit,test=test,voom=v,design=design,metadata=m,table=tab),file.path(out,paste0(tag,'_model.rds')))
 wr(data.frame(sample_id=m$sample_id,donor_id=m$donor_id,time=m$time,library_size=y$samples$lib.size,norm_factor=y$samples$norm.factors),paste0(tag,'_samples.tsv'))
 # Duplicate symbols resolved by highest mean abundance, independent of time effects.
 ix<-order(-tab$logCPM,tab$feature_id);ix<-ix[!is.na(tab$gene_symbol[ix])&nzchar(tab$gene_symbol[ix])];ix<-ix[!duplicated(tab$gene_symbol[ix])];vv<-v[ix,];sy<-tab$gene_symbol[ix]
 pre<-which(m$time=='PRE');post<-which(m$time=='POST');pre<-pre[match(m$donor_id[post],m$donor_id[pre])];stopifnot(!anyNA(pre))
 dd<-v$E[,post,drop=FALSE]-v$E[,pre,drop=FALSE]
 for(j in seq_along(post))loos[[paste(tag,j)]]<-data.frame(scenario=sc,region=reg,feature_id=rownames(dd),left_out_donor=as.character(m$donor_id[post[j]]),mean_log_expression_change=rowMeans(dd[,-j,drop=FALSE]))
 for(lib in names(gmt)){
  sets<-lapply(gmt[[lib]],function(s)which(sy%in%s));coverage[[paste(tag,lib)]]<-data.frame(scenario=sc,region=reg,library=lib,pathway=names(sets),n_measured=lengths(sets),n_library=lengths(gmt[[lib]]));sets<-sets[lengths(sets)>0]
  for(cor in c(NA_real_,.01,.05)){
   ca<-camera(vv,index=sets,design=design,contrast=coef,inter.gene.cor=cor,sort=FALSE);ca$pathway<-rownames(ca);ca$scenario<-sc;ca$region<-reg;ca$library<-lib;ca$correlation<-if(is.na(cor))'estimated_primary' else as.character(cor);ca$BH<-p.adjust(ca$PValue,'BH');cams[[paste(tag,lib,cor)]]<-ca
  }
  for(nm in names(sets)){
   d<-colMeans(vv$E[sets[[nm]],post,drop=FALSE])-colMeans(vv$E[sets[[nm]],pre,drop=FALSE]);n<-length(d);est<-mean(d);se<-sd(d)/sqrt(n);p<-if(se>0)2*pt(-abs(est/se),n-1)else NA_real_;crit<-qt(.975,n-1)
   means[[paste(tag,lib,nm)]]<-data.frame(scenario=sc,region=reg,library=lib,pathway=nm,n_pairs=n,n_genes=length(sets[[nm]]),mean_delta=est,SE=se,CI_low=est-crit*se,CI_high=est+crit*se,PValue=p)
   deltas[[paste(tag,lib,nm)]]<-data.frame(scenario=sc,region=reg,library=lib,pathway=nm,donor_id=m$donor_id[post],delta=d)
  }
 }
 status[[tag]]<-data.frame(scenario=sc,region=reg,n_pairs=length(pair),status='complete')
}
join<-function(z){if(length(z)==0)return(data.frame());cols<-unique(unlist(lapply(z,names)));do.call(rbind,lapply(z,function(t){for(k in setdiff(cols,names(t)))t[[k]]<-NA;t[,cols,drop=FALSE]}))}
if(length(genes)==0){wr(join(status),'model_status.tsv');stop('No estimable models; see model_status.tsv')};g<-join(genes);g$BH_joint_regions<-NA_real_;for(sc in unique(g$scenario)){idx<-which(g$scenario==sc & g$region!='whole');g$BH_joint_regions[idx]<-p.adjust(g$PValue[idx],'BH')};wr(g,'all_gene_results.tsv')
ca<-join(cams);ca$BH_joint_regions<-NA_real_;for(k in unique(paste(ca$scenario,ca$library,ca$correlation))){idx<-which(paste(ca$scenario,ca$library,ca$correlation)==k & ca$region!='whole');ca$BH_joint_regions[idx]<-p.adjust(ca$PValue[idx],'BH')};wr(ca,'all_camera_results.tsv')
mu<-join(means);mu$BH<-ave(mu$PValue,interaction(mu$scenario,mu$region,mu$library,drop=TRUE),FUN=function(p)p.adjust(p,'BH'));mu$BH_joint_regions<-NA_real_;for(k in unique(paste(mu$scenario,mu$library))){ii<-which(paste(mu$scenario,mu$library)==k & mu$region!='whole');mu$BH_joint_regions[ii]<-p.adjust(mu$PValue[ii],'BH')};wr(mu,'all_pathway_mean_tests.tsv');wr(join(deltas),'all_pathway_donor_deltas.tsv');wr(join(loos),'all_gene_leave_one_out.tsv');wr(join(coverage),'pathway_coverage.tsv');wr(join(status),'model_status.tsv');capture.output(sessionInfo(),file=file.path(out,'R_sessionInfo.txt'))
cat('STATISTICS_COMPLETE\n')



