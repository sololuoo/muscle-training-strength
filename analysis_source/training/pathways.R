options(stringsAsFactors=FALSE,warn=1)
suppressPackageStartupMessages({library(edgeR);library(limma);library(Matrix);library(jsonlite)})
args<-commandArgs(TRUE); R<-normalizePath(args[1],mustWork=TRUE); OLD<-R; O<-file.path(R,'results/training');dir.create(O,recursive=TRUE,showWarnings=FALSE)
wr<-function(x,p){if(is.character(p)&&endsWith(p,'.gz')){con<-gzfile(p,'wt');on.exit(close(con));write.table(x,con,sep='\t',quote=FALSE,row.names=FALSE,na='NA')}else write.table(x,p,sep='\t',quote=FALSE,row.names=FALSE,na='NA')}
libs<-c(Hallmark='h.all.v2025.1.Hs.symbols.gmt',Reactome='c2.cp.reactome.v2025.1.Hs.symbols.gmt',GO_BP='c5.go.bp.v2025.1.Hs.symbols.gmt')
assets<-fromJSON(file.path(R,'input/training_assets_manifest.json'))$assets
blocks<-args[3]
allsummary<-list()
for(block in blocks){
 for(scenario in c('existing_QC','design_filter')){
  od<-file.path(O,block,scenario);dir.create(od,recursive=TRUE,showWarnings=FALSE);if(file.exists(file.path(od,'COMPLETE.json'))){cat('RESUME_SKIP',block,scenario,'\n');next}
  {
   old<-readRDS(file.path(OLD,'results/replication',block,'model_objects.rds'));m<-old$samples;des<-old$design;coef<-old$coef;post<-which(m$post==1);pre<-which(m$post==0);pre<-pre[match(m$donor_id[post],m$donor_id[pre])]
   if(scenario=='existing_QC'||is.null(old$dge)){v<-old$v;expr<-old$expression;f<-old$annotation;tab<-read.delim(file.path(OLD,'results/replication',block,'all_features_DE.tsv'));if(scenario=='design_filter'){writeLines('Array RMA data: no count filterByExpr applies; existing full nonconstant feature model reused.',file.path(od,'array_reuse.txt'))}}
   else{a<-assets[assets$block_id==block,];raw<-read.delim(gzfile(a$matrix_path),check.names=FALSE);x<-as.matrix(raw[,-1]);storage.mode(x)<-'double';rownames(x)<-raw[[1]];x<-x[,m$sample_id,drop=FALSE];f<-read.delim(a$feature_path,check.names=FALSE)}
  }
  refit<-scenario=='design_filter'&&(block%in%c('Type_I','Type_IIA')||!is.null(old$dge))
  if(refit){
   d0<-DGEList(x);keep<-filterByExpr(d0,design=des);oldkeep<-rownames(x)%in%rownames(if(block%in%c('Type_I','Type_IIA'))old$y else old$dge);wr(data.frame(f,existing_keep=oldkeep,design_keep=keep,newly_retained=keep&!oldkeep),file.path(od,'feature_filter_ledger.tsv'))
   d<-calcNormFactors(d0[keep,,keep.lib.sizes=FALSE]);d<-estimateDisp(d,des,robust=TRUE);fit<-glmQLFit(d,des,robust=TRUE);tt<-topTags(glmQLFTest(fit,coef=coef),n=Inf,sort.by='none')$table;v<-voom(d,des,plot=FALSE);lf<-eBayes(lmFit(v,des),robust=TRUE);se<-lf$stdev.unscaled[,coef]*sqrt(lf$s2.post);ci<-qt(.975,lf$df.total)*se
   f<-f[keep,,drop=FALSE];tab<-data.frame(feature_id=rownames(tt),log2FC=tt$logFC,logCPM=tt$logCPM,PValue=tt$PValue,BH=p.adjust(tt$PValue,'BH'),voom_beta=lf$coefficients[,coef],voom_CI_low=lf$coefficients[,coef]-ci,voom_CI_high=lf$coefficients[,coef]+ci,symbol=f$symbol);expr<-v$E
  }
  stopifnot(identical(rownames(expr),f$feature_id),length(post)==length(pre),!anyNA(pre));wr(tab,file.path(od,'all_features_DE.tsv.gz'));wr(m,file.path(od,'samples.tsv'));wr(data.frame(sample=colnames(expr),des,check.names=FALSE),file.path(od,'design.tsv'))
  ok<-!is.na(f$symbol)&nzchar(f$symbol);if('mapping_admissible'%in%names(f))ok<-ok&f$mapping_admissible;ord<-order(-rowMeans(expr),f$feature_id);sel<-ord[ok[ord]];sel<-sel[!duplicated(f$symbol[sel])];syms<-f$symbol[sel];vv<-v[sel,];ee<-if(is.list(vv))vv$E else as.matrix(vv);gene<-tab[match(f$feature_id[sel],tab$feature_id),];gene$symbol<-syms;wr(gene,file.path(od,'unique_symbol_DE.tsv.gz'));wr(data.frame(f,selected_symbol=seq_len(nrow(f))%in%sel),file.path(od,'symbol_mapping_ledger.tsv'))
  modeldata<-list(v=vv,design=des,coef=coef,metadata=m,symbols=syms,post=post,pre=pre);saveRDS(modeldata,file.path(od,'pathway_model.rds'))
  for(lib in names(libs)){
   raw<-strsplit(readLines(file.path(args[2],libs[[lib]])),'\t',fixed=TRUE);sets<-setNames(lapply(raw,function(z)unique(z[-c(1,2)])),vapply(raw,`[`,character(1),1));ix<-lapply(sets,function(z)which(syms%in%z));nn<-lengths(ix);eligible<-nn>=2;cov<-data.frame(pathway=names(ix),definition_genes=lengths(sets),measured_genes=nn,estimable=eligible,old_15_500_rule=nn>=15&nn<=500);wr(cov,file.path(od,paste0(lib,'_coverage.tsv')))
   cs<-list();for(cor in c(NA_real_,.01,.05)){
    cam<-camera(vv,index=ix[eligible],design=des,contrast=coef,inter.gene.cor=cor,sort=FALSE);ca<-data.frame(pathway=rownames(cam),cam,check.names=FALSE);ca$scenario<-if(is.na(cor))'estimated_residual_correlation'else paste0('fixed_',cor);ca$BH_estimable<-p.adjust(ca$PValue,'BH');ca$BH_declared_library<-p.adjust(ca$PValue,'BH',n=length(ix));cs[[length(cs)+1]]<-ca
   }
   cols<-unique(unlist(lapply(cs,names)));cs<-lapply(cs,function(z){for(k in setdiff(cols,names(z)))z[[k]]<-NA;z[,cols]});cam<-do.call(rbind,cs);wr(cam,file.path(od,paste0(lib,'_camera.tsv.gz')))
   ts<-list();ds<-list();for(nm in names(ix)){
    j<-ix[[nm]];n<-length(post);if(length(j)>=2){delta<-colMeans(ee[j,post,drop=FALSE])-colMeans(ee[j,pre,drop=FALSE]);est<-mean(delta);se<-sd(delta)/sqrt(n);pv<-if(is.finite(se)&&se>0)2*pt(-abs(est/se),n-1)else NA_real_;ci<-qt(.975,n-1)*se;loo<-(sum(delta)-delta)/(n-1)}else{delta<-rep(NA_real_,n);est<-se<-pv<-ci<-NA_real_;loo<-delta}
    ts[[nm]]<-data.frame(pathway=nm,n_pairs=n,measured_genes=length(j),mean_change=est,SE=se,CI_low=est-ci,CI_high=est+ci,PValue=pv,LOO_min=if(all(is.na(loo)))NA else min(loo),LOO_max=if(all(is.na(loo)))NA else max(loo));ds[[nm]]<-data.frame(pathway=nm,donor_id=m$donor_id[post],delta=delta)
   };t<-do.call(rbind,ts);t$BH_estimable<-p.adjust(t$PValue,'BH');t$BH_declared_library<-p.adjust(ifelse(is.finite(t$PValue),t$PValue,1),'BH');wr(t,file.path(od,paste0(lib,'_donor_mean.tsv.gz')));wr(do.call(rbind,ds),file.path(od,paste0(lib,'_donor_deltas.tsv.gz')))
   allsummary[[paste(block,scenario,lib)]]<-data.frame(block=block,expression_scenario=scenario,library=lib,declared_sets=length(ix),measured_2plus=sum(eligible),new_beyond_15_500=sum(eligible&!cov$old_15_500_rule),camera_estimated_BH=sum(cam$BH_declared_library<.05&cam$scenario=='estimated_residual_correlation'),donor_mean_BH=sum(t$BH_declared_library<.05));cat('PATH_COMPLETE',block,scenario,lib,'\n')
  }
  write_json(list(block=block,scenario=scenario,features=nrow(tab),symbols=length(syms),pairs=length(post),gene_BH=sum(tab$BH<.05),no_force_read=TRUE),file.path(od,'COMPLETE.json'),pretty=TRUE,auto_unbox=TRUE)
 }
}
wr(do.call(rbind,allsummary),file.path(O,paste0(args[3],'_summary.tsv')));capture.output(sessionInfo(),file=file.path(O,paste0(args[3],'_sessionInfo.txt')));cat('TRAINING_COMPLETE\n')
