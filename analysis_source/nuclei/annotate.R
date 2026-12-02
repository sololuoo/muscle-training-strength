qc_marker_sets <- function() list(Myonuclei=c('TTN','NEB','ACTA1','DES','RYR1','DMD','MYOM1','RBM20'),FAP=c('PDGFRA','DCN','LUM','COL1A1','COL3A1','DPT'),Endothelial=c('PECAM1','VWF','KDR','EMCN','CDH5','ESAM'),Pericyte=c('RGS5','PDGFRB','CSPG4','MCAM','NOTCH3'),Smooth_muscle=c('MYH11','ACTA2','TAGLN','CNN1','MYLK'),Satellite=c('PAX7','MYF5','NCAM1','VCAM1','CALCR'),Immune=c('PTPRC','LST1','TYROBP','FCER1G','CD3D','MS4A1'),Schwann=c('SOX10','PLP1','S100B','MPZ','SLC1A3'),Adipocyte=c('ADIPOQ','PLIN1','FABP4','LEP','CIDEC'))
qc_annotation <- function(anno,cluster,symbols,ids,sample_id,npar){
 sets<-qc_marker_sets();subs<-list(Type_I=c('MYH7','ATP2A2','TNNI1','TNNT1','MYL2','MYL3'),Type_IIA=c('MYH2','ATP2A1','TNNI2','TNNT3','MYLPF'),Type_IIX=c('MYH1','ATP2A1','TNNI2','TNNT3','MYLPF'))
 lognorm<-log1p(t(t(anno)/pmax(Matrix::colSums(anno),1))*10000);global<-Matrix::rowMeans(lognorm)
 evs<-list();details<-list();maps<-c();conf<-c();broadmap<-c()
 for(cl in sort(unique(cluster))){
  ix<-which(cluster==cl);avg<-Matrix::rowMeans(lognorm[,ix,drop=FALSE]);detect<-Matrix::rowMeans(anno[,ix,drop=FALSE]>0);z<-avg-global
  score<-vapply(sets,function(gs){j<-which(symbols%in%gs);if(!length(j))return(-Inf);mean(z[j])},numeric(1))
  support<-vapply(sets,function(gs)sum(symbols%in%gs & detect>=npar('annotation_marker_detection')),integer(1));ord<-order(score,decreasing=TRUE);top<-names(score)[ord[1]];runner<-names(score)[ord[2]]
  broad<-if(support[top]>=2 && score[top]>=npar('annotation_score_min'))top else 'Unknown'
  if(broad!='Unknown' && support[runner]>=2 && score[runner]>0.7*score[top])broad<-'Mixed'
  label<-broad
  if(broad=='Myonuclei'){
   ss<-vapply(subs,function(gs){j<-which(symbols%in%gs);mean(avg[j])},numeric(1));si<-order(ss,decreasing=TRUE);sub<-names(ss)[si[1]];anchor<-c(Type_I='MYH7',Type_IIA='MYH2',Type_IIX='MYH1')[[sub]]
   supported<-sum(symbols%in%subs[[sub]] & detect>=npar('annotation_marker_detection'))>=3 && any(symbols==anchor & detect>=npar('annotation_anchor_detection'))
   label<-if(supported && ss[si[1]]-ss[si[2]]>=npar('annotation_subtype_margin'))sub else 'Myonuclei_unresolved'
  }
  maps[cl]<-label;broadmap[cl]<-broad;conf[cl]<-if(label%in%c('Unknown','Mixed','Myonuclei_unresolved'))'uncertain' else 'multi_marker_provisional'
  evs[[cl]]<-data.frame(sample_id=sample_id,cluster=cl,n_nuclei=length(ix),assigned_type=label,broad_type=broad,marker_set=names(score),enrichment_score=score,n_detected_markers=support)
  jj<-which(symbols%in%unique(c(unlist(sets),unlist(subs))));details[[cl]]<-data.frame(feature_id=ids[jj],gene_symbol=symbols[jj],mean_log1pCP10k=avg[jj],fraction_detected=detect[jj],global_enrichment=z[jj])
 }
 list(label=unname(maps[cluster]),confidence=unname(conf[cluster]),broad=unname(broadmap[cluster]),evidence=do.call(rbind,evs),details=details,sets=sets)
}
