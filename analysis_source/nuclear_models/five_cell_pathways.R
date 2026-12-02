#!/usr/bin/env Rscript
# Complete pathway libraries on the five existing non-myofibre voom models.
options(stringsAsFactors=FALSE,warn=1)
suppressPackageStartupMessages({library(limma);library(jsonlite)})
root<-normalizePath(commandArgs(TRUE)[1],mustWork=TRUE);base<-dirname(root)
old<-file.path(root,'results/cell')
gmt<-commandArgs(TRUE)[2]
out<-file.path(root,'results/pathways');dir.create(out,recursive=TRUE,showWarnings=FALSE)
wr<-function(x,p){con<-if(endsWith(p,'.gz'))gzfile(p,'wt')else file(p,'wt');on.exit(close(con));write.table(x,con,sep='\t',quote=FALSE,row.names=FALSE,na='NA')}
libs<-c(Hallmark='h.all.v2025.1.Hs.symbols.gmt',Reactome='c2.cp.reactome.v2025.1.Hs.symbols.gmt',GO_BP='c5.go.bp.v2025.1.Hs.symbols.gmt')
sets<-lapply(libs,function(fn){z<-strsplit(readLines(file.path(gmt,fn)),'\t',fixed=TRUE);setNames(lapply(z,function(v)unique(v[-c(1,2)])),vapply(z,`[`,character(1),1))})
cells<-c('FAP','Endothelial','Pericyte','Satellite','Immune');all<-list();covs<-list();sums<-list()
for(cell in cells){
 od<-file.path(out,cell);dir.create(od,recursive=TRUE,showWarnings=FALSE)
 z<-readRDS(file.path(old,paste0(cell,'_model.rds')))
 stopifnot(identical(rownames(z$voom$E),z$tab$feature_id),nrow(z$design)==ncol(z$voom$E),nrow(z$m)==nrow(z$design))
 ord<-order(-rowMeans(z$voom$E),z$tab$feature_id);sym<-z$tab$gene_symbol
 ord<-ord[!is.na(sym[ord])&nzchar(sym[ord])];ord<-ord[!duplicated(sym[ord])]
 v<-z$voom[ord,];sym<-sym[ord];coef<-which(colnames(z$design)=='trained')
 post<-which(z$m$trained_status=='Trained');pre<-which(z$m$trained_status=='Untrained');pre<-pre[match(z$m$donor_id[post],z$m$donor_id[pre])]
 stopifnot(length(coef)==1,!anyNA(pre),length(post)*2==nrow(z$m),qr(z$design)$rank==ncol(z$design))
 wr(data.frame(z$tab,selected_symbol=seq_len(nrow(z$tab))%in%ord),file.path(od,'reused_gene_DE_and_mapping.tsv.gz'))
 wr(z$m,file.path(od,'reused_samples.tsv'))
 wr(data.frame(symbol=sym,v$E,check.names=FALSE),file.path(od,'reused_symbol_voom_expression.tsv.gz'))
 saveRDS(list(v=v,design=z$design,coef=coef,metadata=z$m,symbols=sym,post=post,pre=pre),file.path(od,'pathway_model.rds'))
 for(lib in names(sets)){
  cat('CAMERA_START',cell,lib,format(Sys.time()),'\n')
  idx<-lapply(sets[[lib]],function(s)which(sym%in%s));n<-lengths(idx);eligible<-n>=2
  cov<-data.frame(cell_type=cell,library=lib,pathway=names(idx),definition_genes=lengths(sets[[lib]]),measured_genes=n,estimable=eligible,historical_15_500=n>=15&n<=500)
  wr(cov,file.path(od,paste0(lib,'_coverage.tsv')));covs[[paste(cell,lib)]]<-cov
  rr<-list()
  for(rho in c(NA_real_,.01,.05)){
   cam<-camera(v,index=idx[eligible],design=z$design,contrast=coef,inter.gene.cor=rho,sort=FALSE)
   tab<-data.frame(cell_type=cell,library=lib,pathway=rownames(cam),cam,check.names=FALSE)
   tab$method<-if(is.na(rho))'estimated_residual_correlation'else paste0('fixed_',rho)
   tab$BH_estimable<-p.adjust(tab$PValue,'BH');tab$BH_declared_library<-p.adjust(tab$PValue,'BH',n=length(idx))
   tab$n_pairs<-length(post);tab$n_expression_symbols<-length(sym)
   if(!'Correlation'%in%names(tab))tab$Correlation<-rho
   rr[[length(rr)+1]]<-tab
  }
  cols<-unique(unlist(lapply(rr,names)));rr<-lapply(rr,function(a){for(k in setdiff(cols,names(a)))a[[k]]<-NA;a[,cols]})
  tab<-do.call(rbind,rr);wr(tab,file.path(od,paste0(lib,'_camera.tsv.gz')));all[[paste(cell,lib)]]<-tab
  sums[[paste(cell,lib)]]<-data.frame(cell_type=cell,library=lib,n_pairs=length(post),declared=length(idx),estimable=sum(eligible),outside_old_size_range=sum(eligible&!cov$historical_15_500),estimated_BH05=sum(tab$BH_declared_library<.05&tab$method=='estimated_residual_correlation'),fixed001_BH05=sum(tab$BH_declared_library<.05&tab$method=='fixed_0.01'),fixed005_BH05=sum(tab$BH_declared_library<.05&tab$method=='fixed_0.05'))
  # Descriptive paired set expression; no new hypothesis test or selection by p.
  if(lib=='Hallmark'){
   d<-do.call(rbind,lapply(names(idx),function(nm){jj<-idx[[nm]];if(length(jj)<2)return(NULL);data.frame(cell_type=cell,pathway=nm,donor_id=z$m$donor_id[post],untrained=colMeans(v$E[jj,pre,drop=FALSE]),trained=colMeans(v$E[jj,post,drop=FALSE]),delta=colMeans(v$E[jj,post,drop=FALSE])-colMeans(v$E[jj,pre,drop=FALSE]),measured_genes=length(jj))}))
   wr(d,file.path(od,'Hallmark_donor_descriptive.tsv.gz'))
  }
 }
}
a<-do.call(rbind,all);cv<-do.call(rbind,covs)
a$BH_joint_5cells_library<-NA_real_;a$BH_joint_5cells_3libraries<-NA_real_
for(method in unique(a$method)){
 ii<-which(a$method==method);a$BH_joint_5cells_3libraries[ii]<-p.adjust(a$PValue[ii],'BH',n=nrow(cv))
 for(lib in unique(a$library)){j<-which(a$method==method&a$library==lib);a$BH_joint_5cells_library[j]<-p.adjust(a$PValue[j],'BH',n=sum(cv$library==lib))}
}
wr(a,file.path(out,'all_five_cells_camera_complete.tsv.gz'));wr(cv,file.path(out,'all_coverage.tsv.gz'));wr(do.call(rbind,sums),file.path(out,'completion_summary.tsv'))
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
write_json(list(cells=cells,libraries=names(libs),gene_DE='reused, not refitted',background='existing CPM-filtered, TMM-normalized saved voom with donor+trained design',pair_unit='donor, terminal trained versus contralateral untrained leg',methods=c('estimated residual correlation','.01','.05'),small_sets='<2 measured members retained in ledger, no pathway inference',minimum_or_maximum_set_size='no additional filter',joint_families='5 added cells within library; 5 cells x 3 libraries; separately per correlation setting',new_association='none'),file.path(out,'COMPLETE.json'),auto_unbox=TRUE,pretty=TRUE)
cat('PATHWAYS_COMPLETE',format(Sys.time()),'\n')
