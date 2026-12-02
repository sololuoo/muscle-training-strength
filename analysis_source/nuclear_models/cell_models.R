atlas_excluded <- Sys.getenv("ATLAS_EXCLUDED_DONOR")
stopifnot(nzchar(atlas_excluded))
#!/usr/bin/env Rscript
options(stringsAsFactors=FALSE,warn=1)
suppressPackageStartupMessages({library(edgeR);library(limma);library(Matrix)})
root<-commandArgs(TRUE)[1];base<-dirname(root)
inp<-commandArgs(TRUE)[2]
disc<-root
out<-file.path(root,'results/cell');dir.create(out,recursive=TRUE,showWarnings=FALSE)
rd<-function(p)read.delim(p,check.names=FALSE)
wr<-function(x,n)write.table(x,file.path(out,n),sep='\t',quote=FALSE,row.names=FALSE,na='NA')

features<-rd(file.path(inp,'features.tsv'));m<-rd(file.path(inp,'metadata_primary_review_refined.tsv'))
x<-as.matrix(readMM(file.path(inp,'raw_counts_primary_review_refined.mtx')))
stopifnot(ncol(x)==nrow(m),nrow(x)==nrow(features),all(x>=0),all(x==floor(x)),all(colSums(x)==m$library_umi),!anyDuplicated(m$pseudobulk_id))
rownames(x)<-features$feature_id;colnames(x)<-m$pseudobulk_id
writeLines(c(file.path(inp,'features.tsv'),file.path(inp,'metadata_primary_review_refined.tsv'),file.path(inp,'raw_counts_primary_review_refined.mtx')),file.path(out,'input_paths.txt'))
libs<-c(Hallmark='h.all.v2025.1.Hs.symbols.gmt',Reactome='c2.cp.reactome.v2025.1.Hs.symbols.gmt')
sets<-lapply(libs,function(fn){a<-strsplit(readLines(file.path(commandArgs(TRUE)[3],fn)),'\t',fixed=TRUE);setNames(lapply(a,function(z)unique(z[-c(1,2)])),vapply(a,`[`,character(1),1))})
ecmnames<-grep('EXTRACELLULAR_MATRIX|COLLAGEN|BASEMENT_MEMBRANE|INTEGRIN_CELL_SURFACE|ECM_PROTEOGLYCANS',names(sets$Reactome),value=TRUE)
ecmgenes<-unique(c(sets$Hallmark$HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION,unlist(sets$Reactome[ecmnames])))
wr(data.frame(pathway=c('HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION',ecmnames)), 'ECM_annotation_pathways.tsv')
getpairs<-function(type){
 a<-m[m$cell_type==type & m$donor_id!=atlas_excluded & m$n_nuclei>=30 & m$library_umi>=10000,,drop=FALSE]
 good<-names(which(table(a$donor_id)==2));a<-a[a$donor_id%in%good,,drop=FALSE]
 a<-a[order(a$donor_id,match(a$trained_status,c('Untrained','Trained'))),,drop=FALSE]
 if(nrow(a))stopifnot(all(table(a$donor_id,a$trained_status)==1))
 a$donor<-factor(a$donor_id);a$trained<-as.integer(a$trained_status=='Trained');a
}
alltypes<-c('Type_I','Type_IIA','FAP','Endothelial','Pericyte','Satellite','Immune','Smooth_muscle','Adipocyte')
ledger<-do.call(rbind,lapply(alltypes,function(tp){a<-getpairs(tp);data.frame(cell_type=tp,n_complete_pairs=nrow(a)/2,n_pseudobulk_all=sum(m$cell_type==tp),status=if(nrow(a)>=4)'paired_model_exploratory' else 'no_estimable_paired_model',note=if(nrow(a)==4)'two_donors_only_extremely_imprecise' else '')}))
wr(ledger,'cell_pair_coverage.tsv')
# Main interaction uses existing type-specific expression and gene universe, one contrast per donor.
mi<-rd(file.path(disc,'metadata/discovery_Type_I_samples.tsv'));ma<-rd(file.path(disc,'metadata/discovery_Type_IIA_samples.tsv'))
li<-rd(file.path(disc,'results/discovery/Type_I_logCPM.tsv'));la<-rd(file.path(disc,'results/discovery/Type_IIA_logCPM.tsv'))
common<-sort(intersect(mi$donor_id,ma$donor_id));genes<-intersect(li$feature_id,la$feature_id)
stopifnot(length(common)==16,!(atlas_excluded%in%common))
mat<-function(z){r<-z$feature_id;z<-as.matrix(z[,-1]);rownames(z)<-r;z}
li<-mat(li);la<-mat(la)
dd<-sapply(common,function(d){ai<-ma[ma$donor_id==d,];ii<-mi[mi$donor_id==d,];
 (la[genes,ai$pseudobulk_id[ai$trained_status=='Trained']]-la[genes,ai$pseudobulk_id[ai$trained_status=='Untrained']])-(li[genes,ii$pseudobulk_id[ii$trained_status=='Trained']]-li[genes,ii$pseudobulk_id[ii$trained_status=='Untrained']])})
design<-matrix(1,length(common),1,dimnames=list(common,'IIA_minus_I_training_difference'))
fit<-eBayes(lmFit(dd,design),robust=TRUE,trend=FALSE)
tab<-topTable(fit,coef=1,number=Inf,sort.by='none',confint=.95)
tab$feature_id<-rownames(tab);tab$gene_symbol<-features$gene_symbol[match(tab$feature_id,features$feature_id)]
tab$n_donors<-length(common);tab$raw_mean_difference<-rowMeans(dd);tab$raw_SE<-apply(dd,1,sd)/sqrt(ncol(dd))
tab$moderated_SE<-sqrt(fit$s2.post)*fit$stdev.unscaled[,1];tab$moderated_df<-fit$df.total;tab$residual_df<-fit$df.residual
tab$overall_expression_for_mapping<-(rowMeans(li[genes,,drop=FALSE])+rowMeans(la[genes,,drop=FALSE]))/2
tab$ordinary_t<-tab$raw_mean_difference/tab$raw_SE;tab$ordinary_P<-2*pt(-abs(tab$ordinary_t),df=ncol(dd)-1);tab$ordinary_BH<-p.adjust(tab$ordinary_P,'BH')
loo<-sapply(seq_along(common),function(k)rowMeans(dd[,-k,drop=FALSE]));tab$LODO_same_sign_fraction<-rowMeans(sign(loo)==sign(tab$logFC));tab$LODO_min<-apply(loo,1,min);tab$LODO_max<-apply(loo,1,max)
wr(tab,'interaction_all_genes.tsv');wr(data.frame(feature_id=genes,dd,check.names=FALSE),'interaction_donor_difference_of_differences.tsv')
wr(data.frame(donor_id=common,disease_group=mi$disease_group[match(common,mi$donor_id)]),'interaction_donors.tsv')
wr(rbind(mi[mi$donor_id%in%common,],ma[ma$donor_id%in%common,]),'interaction_samples.tsv')
choose<-function(symbols,abundance){o<-order(-abundance,seq_along(symbols));o<-o[!is.na(symbols[o]) & nzchar(symbols[o])];o[!duplicated(symbols[o])]}
ix<-choose(tab$gene_symbol,tab$overall_expression_for_mapping);ds<-dd[ix,,drop=FALSE];rownames(ds)<-tab$gene_symbol[ix]
wr(data.frame(feature_id=tab$feature_id,gene_symbol=tab$gene_symbol,overall_expression=tab$overall_expression_for_mapping,selected=seq_len(nrow(tab))%in%ix),'interaction_symbol_mapping.tsv')
run_camera<-function(expr,design,contrast,symbols,effects,prefix){
 res<-list()
 for(lib in names(sets)){
  idx<-lapply(sets[[lib]],function(s)which(symbols%in%s));cov<-data.frame(pathway=names(idx),n_database=lengths(sets[[lib]]),n_measured=lengths(idx));cov$tested<-cov$n_measured>=15 & cov$n_measured<=500
  wr(cov,paste0(prefix,'_',lib,'_coverage.tsv'));idx<-idx[cov$tested]
  z<-camera(expr,index=idx,design=design,contrast=contrast,inter.gene.cor=.01,sort=FALSE);z$pathway<-rownames(z);z$BH<-p.adjust(z$PValue,'BH');z$library<-lib
  z$mean_effect<-vapply(idx,function(j)mean(effects[j]),numeric(1));z$fraction_positive<-vapply(idx,function(j)mean(effects[j]>0),numeric(1))
  wr(z,paste0(prefix,'_',lib,'_camera.tsv'));res[[lib]]<-z
 }
 do.call(rbind,res)
}
cam<-run_camera(ds,design,1,rownames(ds),tab$logFC[ix],'interaction')
saveRDS(list(dd=dd,fit=fit,design=design,table=tab),file.path(out,'interaction_model.rds'))
# Every new non-myofibre contrast uses raw, reviewed pseudobulk and donor pairing.
res<-list();pathres<-list();exprres<-list();qcres<-list()
for(tp in alltypes){
 a<-getpairs(tp);n<-nrow(a)/2
 if(n<2)next
 cat('CELL',tp,n,format(Sys.time()),'\n')
 if(tp%in%c('Type_I','Type_IIA')){
  z<-readRDS(file.path(disc,'results/discovery',paste0(tp,'_model.rds')));a<-z$m;y<-z$y;de<-z$tab;v<-z$voom;des<-z$design
 }else{
  xx<-x[,a$pseudobulk_id,drop=FALSE];keep<-rowSums(cpm(xx)>=1)>=n
  des<-model.matrix(~donor+trained,a);stopifnot(qr(des)$rank==ncol(des),nrow(des)>ncol(des))
  y<-calcNormFactors(DGEList(xx[keep,,drop=FALSE]),method='TMM');y<-estimateDisp(y,des,robust=TRUE)
  model<-glmQLFit(y,des,robust=TRUE);de<-glmQLFTest(model,coef='trained')$table;de$feature_id<-rownames(de);de$gene_symbol<-features$gene_symbol[match(de$feature_id,features$feature_id)];de$BH_within<-p.adjust(de$PValue,'BH')
  v<-voom(y,des,plot=FALSE);vf<-eBayes(lmFit(v,des),robust=TRUE);ci<-topTable(vf,coef='trained',number=Inf,sort.by='none',confint=.95)
  de$voom_logFC<-ci[de$feature_id,'logFC'];de$voom_CI_L<-ci[de$feature_id,'CI.L'];de$voom_CI_R<-ci[de$feature_id,'CI.R']
  saveRDS(list(m=a,y=y,design=des,model=model,voom=v,voomfit=vf,tab=de),file.path(out,paste0(tp,'_model.rds')))
 }
 de$cell_type<-tp;de$n_pairs<-nrow(a)/2;res[[tp]]<-de[,c('feature_id','gene_symbol','cell_type','n_pairs','logFC','logCPM','PValue','BH_within')]
 wr(de,paste0(tp,'_all_gene_results.tsv'));wr(a,paste0(tp,'_samples.tsv'))
 lc<-cpm(y,log=TRUE,prior.count=2);ind<-choose(de$gene_symbol,de$logCPM)
 vv<-v[ind,];sym<-de$gene_symbol[ind];rownames(vv)<-sym
 cp<-run_camera(vv,des,which(colnames(des)=='trained'),sym,de$logFC[ind],tp);cp$cell_type<-tp;cp$n_pairs<-nrow(a)/2;pathres[[tp]]<-cp
 eg<-which(de$gene_symbol%in%ecmgenes)
 et<-data.frame(feature_id=de$feature_id[eg],gene_symbol=de$gene_symbol[eg],cell_type=tp,mean_logCPM=rowMeans(lc[eg,,drop=FALSE]),mean_untrained_logCPM=rowMeans(lc[eg,a$trained==0,drop=FALSE]),mean_trained_logCPM=rowMeans(lc[eg,a$trained==1,drop=FALSE]),fraction_pseudobulk_detected=rowMeans(y$counts[eg,,drop=FALSE]>0),logFC=de$logFC[eg],PValue=de$PValue[eg],BH_within=de$BH_within[eg],n_pairs=nrow(a)/2)
 exprres[[tp]]<-et
 qs<-a;qs$TMM_factor<-y$samples$norm.factors;qs$filtered_library_size<-y$samples$lib.size;qcres[[tp]]<-qs[,c('pseudobulk_id','donor_id','cell_type','trained_status','n_nuclei','library_umi','TMM_factor','filtered_library_size')]
}
rr<-do.call(rbind,res);rr$BH_across_gene_cell_exploratory<-p.adjust(rr$PValue,'BH');wr(rr,'all_cell_gene_results.tsv')
pp<-do.call(rbind,pathres);pp$BH_across_cell_library_exploratory<-ave(pp$PValue,pp$library,FUN=function(p)p.adjust(p,'BH'));wr(pp,'all_cell_pathways.tsv')
wr(do.call(rbind,exprres),'ECM_member_cell_localization.tsv');wr(do.call(rbind,qcres),'all_cell_sample_QC.tsv')
# Whole classified-nucleus composition is descriptive only: a nucleus is not a fibre.
cm<-m[m$donor_id!=atlas_excluded,];cm$total_retained_nuclei<-ave(cm$n_nuclei,cm$sample_id,FUN=sum);cm$nucleus_fraction<-cm$n_nuclei/cm$total_retained_nuclei
wr(cm,'observed_nucleus_composition_descriptive.tsv')
wr(data.frame(analysis=c('interaction','cell_source'),unit=c('one paired difference-of-differences per donor','one paired bulk profile per donor per condition'),direction=c('(IIA trained-untrained)-(I trained-untrained)','trained-untrained'),status=c('exploratory_new_analysis','exploratory_new_analysis')),'model_estimands.tsv')
capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))
cat('CELL_ANALYSIS_COMPLETE\n')
