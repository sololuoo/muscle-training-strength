atlas_excluded <- Sys.getenv("ATLAS_EXCLUDED_DONOR")
stopifnot(nzchar(atlas_excluded))
#!/usr/bin/env Rscript
options(stringsAsFactors=FALSE,warn=1)
root <- normalizePath(commandArgs(TRUE)[1],mustWork=TRUE)
suppressPackageStartupMessages({library(Matrix);library(Seurat);library(jsonlite)})
out<-file.path(root,'atlas');dir.create(out,recursive=TRUE,showWarnings=FALSE)
stopifnot(!file.exists(file.path(out,'COMPLETE.json')))
set.seed(20261101L);future::plan('sequential')
md<-read.delim(file.path(root,'sample_sheet.tsv'))
md<-md[md$donor_id!=atlas_excluded,];stopifnot(nrow(md)==36,length(unique(md$donor_id))==18)
f<-read.delim(file.path(root,'pseudobulk/features.tsv'))
mats<-list();obs<-list();manifest<-list()
for(sid in md$sample_id){
 p<-file.path(root,'samples',sid)
 path<-file.path(p,'raw_counts_qc_candidate_object.rds')
 cat('READ',sid,format(Sys.time()),'\n');a<-readRDS(path)
 o<-read.delim(file.path(p,'review_refined_nuclei_qc_annotations.tsv.gz'),check.names=FALSE)
 stopifnot(identical(o$barcode,a$obs$barcode),nrow(a$counts)==nrow(f))
 ix<-which(o$primary_keep); o<-o[ix,,drop=FALSE]
 o$cell_id<-paste(sid,o$barcode,sep='::')
 z<-a$counts[,ix,drop=FALSE];colnames(z)<-o$cell_id
 rownames(z)<-f$feature_id
 mats[[sid]]<-z;obs[[sid]]<-o
 manifest[[sid]]<-data.frame(sample_id=sid,input_path=path,input_bytes=file.info(path)$size,n_candidates=ncol(a$counts),n_retained=length(ix))
 rm(a,z,o);gc(verbose=FALSE)
}
z<-do.call(cbind,mats);o<-do.call(rbind,obs);rm(mats,obs);gc(verbose=FALSE)
stopifnot(ncol(z)==207581,nrow(o)==207581,identical(colnames(z),o$cell_id),length(unique(o$cell_type))==12,!anyDuplicated(o$cell_id))
wr<-function(x,name)write.table(x,file.path(out,name),sep='\t',quote=FALSE,row.names=FALSE,na='NA')
wr(do.call(rbind,manifest),'input_manifest.tsv')
cc<-as.data.frame(table(o$sample_id,o$cell_type));names(cc)<-c('sample_id','cell_type','n_nuclei')
cc<-merge(cc,md[,c('sample_id','donor_id','disease_group','trained_status')],by='sample_id',all.x=TRUE,sort=FALSE)
cc$nucleus_fraction<-cc$n_nuclei/ave(cc$n_nuclei,cc$sample_id,FUN=sum)
wr(cc,'composition_all_retained.tsv')
cat('CREATE_SEURAT',format(Sys.time()),'\n')
obj<-CreateSeuratObject(z);rm(z);gc(verbose=FALSE)
obj<-NormalizeData(obj,verbose=FALSE)
obj<-FindVariableFeatures(obj,nfeatures=2000,verbose=FALSE)
wr(data.frame(feature_id=VariableFeatures(obj)),'display_HVG2000.tsv')
# Marker selection only checks existing labels and never controls tested genes.
markers<-c('MYH7','TNNT1','MYH2','TNNT3','MYH1','PECAM1','VWF','PDGFRA','DCN','PTPRC','LST1','RGS5','PDGFRB','PAX7','NCAM1','ACTA2','MYH11','ADIPOQ','PLIN1','NDUFS2','PDLIM3')
ln<-GetAssayData(obj,layer='data');cnt<-GetAssayData(obj,layer='counts')
mr<-list();display<-list()
for(g in markers){
 ii<-which(f$gene_symbol==g);if(!length(ii))next
 ii<-ii[which.max(Matrix::rowMeans(ln[ii,,drop=FALSE]))]
 for(ct in unique(o$cell_type)){
  jj<-which(o$cell_type==ct)
  mr[[length(mr)+1]]<-data.frame(gene_symbol=g,feature_id=f$feature_id[ii],cell_type=ct,n_nuclei=length(jj),mean_log1p_normalized=mean(ln[ii,jj]),fraction_detected=mean(cnt[ii,jj]>0))
 }
 display[[g]]<-as.numeric(ln[ii,])
}
wr(do.call(rbind,mr),'marker_dotplot_data.tsv');rm(ln,cnt);gc(verbose=FALSE)
cat('SCALE_2000_HVG',format(Sys.time()),'\n')
obj<-ScaleData(obj,features=VariableFeatures(obj),verbose=FALSE)
cat('PCA_30',format(Sys.time()),'\n');obj<-RunPCA(obj,npcs=30,verbose=FALSE,seed.use=20261101)
cat('UMAP_ALL',format(Sys.time()),'\n');obj<-RunUMAP(obj,dims=1:25,seed.use=20261101,verbose=TRUE,n.threads=16)
u<-Embeddings(obj,'umap');p<-Embeddings(obj,'pca');stopifnot(nrow(u)==207581,all(is.finite(u)))
tab<-o[,c('cell_id','sample_id','donor_id','disease_group','trained_status','cell_type')]
tab$UMAP1<-u[,1];tab$UMAP2<-u[,2]
write.table(tab,gzfile(file.path(out,'all_retained_nuclei_umap.tsv.gz')),sep='\t',quote=FALSE,row.names=FALSE)
write.table(data.frame(cell_id=o$cell_id,display,check.names=FALSE),gzfile(file.path(out,'display_gene_expression.tsv.gz')),sep='\t',quote=FALSE,row.names=FALSE)
saveRDS(list(pca=p,umap=u,HVG=VariableFeatures(obj),sample_metadata=md),file.path(out,'embedding_small_components.rds'))
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
jsonlite::write_json(list(n_nuclei=nrow(tab),n_samples=36,n_donors=18,n_labels=12,seed=20261101,HVG=2000,PCA=30,UMAP_dimensions=1:25,threads=16,normalization='Seurat NormalizeData defaults',sampling='none',clustering='none',batch_correction='none',scope='descriptive full retained nuclei, original reviewed labels'),file.path(out,'COMPLETE.json'),auto_unbox=TRUE,pretty=TRUE)
cat('ATLAS_COMPLETE',format(Sys.time()),'\n')
