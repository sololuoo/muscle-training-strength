"""GSE270703: sample-aware spatial preparation, exploratory localization, no strength models."""
from pathlib import Path
import sys,json,gzip,hashlib,io
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmread
from scipy.stats import median_abs_deviation
import anndata as ad
import scanpy as sc
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image
R=Path(sys.argv[1]); phase=sys.argv[2] if len(sys.argv)>2 else 'all'
for d in ['results/pseudobulk','results/spatial','figures/spatial','objects','metadata']: (R/d).mkdir(parents=True,exist_ok=True)
O=R/'results/spatial'; F=R/'figures/spatial'; PB=R/'results/pseudobulk'
plt.rcParams.update({'font.size':9,'axes.labelsize':9,'axes.titlesize':10,'xtick.labelsize':8,'ytick.labelsize':8,'legend.fontsize':8,'pdf.fonttype':42,'svg.fonttype':'none'})
figures=[]
def save(fig,name):
 fig.canvas.draw(); sizes=[t.get_fontsize() for t in fig.findobj(matplotlib.text.Text) if t.get_visible() and t.get_text()]; assert min(sizes)>=7
 for ext in ['png','pdf','svg']:fig.savefig(F/f'{name}.{ext}',dpi=220,bbox_inches='tight')
 figures.append(dict(name=name,min_font=min(sizes)));plt.close(fig)
def write(d,p):d.to_csv(p,sep='\t',index=False,na_rep='NA')
members=pd.read_csv(R/'metadata/display_membership.tsv',sep='\t')
files=pd.read_csv(R/'metadata/spatial_files.tsv',sep='\t'); samples=[]; ads=[]; qc=[]; mapping=[]; images={}; hashes={}
for gsm,rr in files.groupby('GSM',sort=True):
 fn=rr.loc[rr.file.str.contains('_matrix.mtx.gz'),'file'].iloc[0]; prefix=fn.removesuffix('matrix.mtx.gz'); p=R/'raw'/fn
 assert p.exists(),f'Missing complete matrix {p}'
 x=mmread(p).tocsr(); ft=pd.read_csv(R/'raw'/(prefix+'features.tsv.gz'),sep='\t',header=None); bar=pd.read_csv(R/'raw'/(prefix+'barcodes.tsv.gz'),sep='\t',header=None)[0].astype(str)
 assert x.shape==(len(ft),len(bar)) and not ft[0].duplicated().any() and not bar.duplicated().any()
 assert np.all(x.data>=0) and np.all(x.data==np.floor(x.data))
 sym=ft[1].fillna(ft[0]).astype(str); unique=pd.Index(sorted(sym.unique())); agg=sparse.csr_matrix((np.ones(len(sym),dtype=np.int64),(np.arange(len(sym)),unique.get_indexer(sym))),shape=(len(sym),len(unique)))
 x=(x.T@agg).tocsr().astype(np.int64);x.eliminate_zeros()
 mapping.extend({'sample':gsm,'feature_id':str(a),'gene_symbol':str(b)} for a,b in zip(ft[0],sym))
 pos=pd.read_csv(R/'raw'/(prefix+'tissue_positions.csv.gz'),header=None)
 if str(pos.iloc[0,0])=='barcode':pos=pos.iloc[1:]
 assert not pos[0].duplicated().any();pos=pos.set_index(0);assert bar.isin(pos.index).all();pos=pos.loc[bar].apply(pd.to_numeric)
 donor=rr.title.iloc[0].split(',')[0]; time='PRE' if 'Sedentary' in rr.title.iloc[0] else 'POST'
 lib=np.asarray(x.sum(axis=1)).ravel(); ng=np.diff(x.indptr); mt=np.asarray(x[:,unique.str.startswith('MT-')].sum(axis=1)).ravel()/np.maximum(lib,1)*100
 keep=(pos[1].to_numpy()==1)&(lib>0); l1=np.log1p(lib[keep]);l2=np.log1p(ng[keep]); t1=np.median(l1)-3*median_abs_deviation(l1);t2=np.median(l2)-3*median_abs_deviation(l2)
 low=(np.log1p(lib)<t1)&(np.log1p(ng)<t2)
 obs=pd.DataFrame({'sample':gsm,'donor':donor,'time':time,'barcode':bar.to_numpy(),'total_counts':lib,'n_genes':ng,'pct_mt':mt,'in_tissue':pos[1].to_numpy(),'primary_keep':keep,'qc_keep':keep&~low,'px_row':pos[4].to_numpy(),'px_col':pos[5].to_numpy()},index=gsm+'_'+bar)
 a=ad.AnnData(x,obs=obs,var=pd.DataFrame(index=unique));a.obsm['spatial']=np.c_[pos[5],pos[4]];ads.append(a[keep].copy())
 scale=json.loads(gzip.open(R/'raw'/(prefix+'scalefactors_json.json.gz'),'rt').read()); ip=R/'raw'/(prefix+'tissue_lowres_image.png.gz'); image=np.asarray(Image.open(gzip.open(ip))) if ip.exists() else None
 outside=None
 if image is not None:
  xy=a.obsm['spatial'][keep]*scale['tissue_lowres_scalef']; inside=(xy[:,0]>=0)&(xy[:,0]<image.shape[1])&(xy[:,1]>=0)&(xy[:,1]<image.shape[0]);outside=int((~inside).sum())
 # A published image/canvas mismatch is preserved, not repaired by guessed rotation/translation.
 images[gsm]=(image if outside==0 else None,scale['tissue_lowres_scalef'])
 qc.append(dict(sample=gsm,donor=donor,time=time,input_spots=len(bar),primary_spots=int(keep.sum()),zero_spots=int((lib==0).sum()),qc_spots=int((keep&~low).sum()),genes=len(unique),low_count_log_cut=t1,low_gene_log_cut=t2,image_available=image is not None,image_outside_spots=outside,image_height=None if image is None else image.shape[0],image_width=None if image is None else image.shape[1]))
 write(obs.reset_index(names='spot_id'),O/f'{gsm}_spot_qc.tsv')
 for f in [p,R/'raw'/(prefix+'features.tsv.gz'),R/'raw'/(prefix+'barcodes.tsv.gz'),R/'raw'/(prefix+'tissue_positions.csv.gz'),R/'raw'/(prefix+'scalefactors_json.json.gz'),ip]:
  if f.exists():hashes[str(f)]=hashlib.sha256(f.read_bytes()).hexdigest()
write(pd.DataFrame(qc),O/'sample_qc.tsv');write(pd.DataFrame(mapping),R/'metadata/feature_mapping.tsv');(R/'metadata/spatial_input_sha256.json').write_text(json.dumps(hashes,indent=2))
assert all(a.var_names.equals(ads[0].var_names) for a in ads), 'Feature universe differs; do not fill unmeasured genes with zero'
A=ad.concat(ads,join='inner'); A.obs.index.name='spot_id';A.var.index.name='gene_symbol'; A.layers['counts']=A.X.copy()
def pb(mask,label,region_col=None):
 cols={};meta=[]
 for sm in A.obs['sample'].unique():
  regs=A.obs.loc[A.obs['sample']==sm,region_col].unique() if region_col else ['whole']
  for reg in regs:
   ix=(A.obs['sample'].to_numpy()==sm)&mask
   if region_col:ix &= A.obs[region_col].to_numpy()==reg
   if not ix.any():continue
   key=sm if region_col is None else sm+'__'+str(reg);cols[key]=np.asarray(A.layers['counts'][ix].sum(axis=0)).ravel().astype(np.int64)
   ob=A.obs.loc[ix].iloc[0];meta.append(dict(sample=key,donor=ob.donor,time=ob.time,region=reg,n_spots=int(ix.sum())))
 d=pd.DataFrame(cols,index=A.var_names);d.index.name='gene_symbol';d.to_csv(PB/f'counts_{label}.tsv',sep='\t');write(pd.DataFrame(meta),PB/f'metadata_{label}.tsv')
pb(np.ones(A.n_obs,bool),'primary');pb(A.obs.qc_keep.to_numpy(),'qc_sensitivity')
A.write_h5ad(R/'objects/spatial_counts.h5ad',compression='gzip')
print('PSEUDOBULK_READY',A.shape,flush=True)
if phase=='counts':sys.exit(0)
sc.pp.normalize_total(A,target_sum=10000);sc.pp.log1p(A); A.raw=A.copy()
sc.pp.highly_variable_genes(A,n_top_genes=2000,batch_key='sample',flavor='seurat')
full=A[:,A.var.highly_variable].copy();sc.pp.scale(full,max_value=10);sc.tl.pca(full,n_comps=30,svd_solver='arpack',random_state=1106);sc.pp.neighbors(full,n_neighbors=15,n_pcs=30,random_state=1106);sc.tl.umap(full,random_state=1106);A.obsm['X_umap_allHVG']=full.obsm['X_umap']
# Exclude target functional members from the region-defining embedding to reduce circular localization.
A.var['target_member']=A.var_names.isin(members.gene_symbol)
embed=A[:,A.var.highly_variable & ~A.var.target_member].copy();sc.pp.scale(embed,max_value=10);sc.tl.pca(embed,n_comps=min(30,embed.n_vars-1),svd_solver='arpack',random_state=1106)
(R/'metadata/embedding_parameters.json').write_text(json.dumps({'all_hvg':int(A.var.highly_variable.sum()),'non_target_hvg':embed.n_vars,'n_pcs':30,'n_neighbors':15,'seed':1106,'target_members_excluded_for_annotation':True},indent=2))
sc.pp.neighbors(embed,n_neighbors=15,n_pcs=min(30,embed.obsm['X_pca'].shape[1]),random_state=1106);sc.tl.umap(embed,random_state=1106)
for res in [.3,.5,.8]:sc.tl.leiden(embed,resolution=res,key_added=f'leiden_{res}',flavor='igraph',n_iterations=2,directed=False,random_state=1106);A.obs[f'leiden_{res}']=embed.obs[f'leiden_{res}']
A.obsm['X_umap']=embed.obsm['X_umap'];A.obsm['X_pca']=embed.obsm['X_pca']
markers={'Slow_fiber_enriched':['MYH7','TNNT1','TNNI1','TNNC1'],'Fast_fiber_enriched':['MYH2','TNNT3','TNNI2','ATP2A1','MYBPC2'],'Stromal_enriched':['PDGFRA','CD34','PI16','DPT']}
annot_genes=sorted(set(sum(markers.values(),[])));write(pd.DataFrame([{'region':k,'gene_symbol':g} for k,v in markers.items() for g in v]),R/'metadata/annotation_markers.tsv')
# Cluster marker z-scores are annotation heuristics, not inferential tests or pure-cell proportions.
mg=[g for g in annot_genes if g in A.var_names]; X=A[:,mg].X.toarray(); z=(X-X.mean(axis=0))/np.maximum(X.std(axis=0),1e-8); Z=pd.DataFrame(z,index=A.obs_names,columns=mg)
cm=Z.groupby(A.obs['leiden_0.5'],observed=True).mean(); scores=pd.DataFrame({k:cm[[g for g in v if g in cm]].mean(axis=1) for k,v in markers.items()});assignment={}
for cl,row in scores.iterrows():
 best=row.idxmax(); positive=(cm.loc[cl,[g for g in markers[best] if g in cm]]>0).sum();assignment[str(cl)]=best if positive>=2 and row[best]>0 else 'Mixed_uncertain'
 if row['Slow_fiber_enriched']>0 and row['Fast_fiber_enriched']>0:assignment[str(cl)]='Mixed_uncertain'
A.obs['region']=A.obs['leiden_0.5'].astype(str).map(assignment)
write(cm.reset_index(),O/'cluster_annotation_marker_z.tsv');write(scores.assign(region=[assignment[str(i)] for i in scores.index]).reset_index(),O/'cluster_annotation_scores.tsv')
write(A.obs.reset_index(names='spot_id'),O/'spot_annotations.tsv');pb(np.ones(A.n_obs,bool),'regions','region');pb(A.obs.qc_keep.to_numpy(),'regions_qc_sensitivity','region')
sample_order=[A.obs.loc[(A.obs.donor==d)&(A.obs.time==t),'sample'].iloc[0] for t in ['PRE','POST'] for d in sorted(A.obs.donor.unique())]
fig,axs=plt.subplots(1,3,figsize=(12,3.8))
for ax,key in zip(axs,['total_counts','n_genes','pct_mt']):
 vals=[A.obs.loc[A.obs['sample']==sm,key].to_numpy() for sm in sample_order];ax.boxplot(vals,showfliers=False);ax.set_xticks(range(1,11),[A.obs.loc[A.obs['sample']==sm,'donor'].iloc[0]+' '+A.obs.loc[A.obs['sample']==sm,'time'].iloc[0] for sm in sample_order],rotation=90);ax.set_ylabel(key)
save(fig,'QC_distributions')
fig,ax=plt.subplots(figsize=(7,4));m=A.obs.region.astype(str).unique();marker_mean=pd.DataFrame(A[:,mg].X.toarray(),columns=mg).groupby(A.obs.region.to_numpy()).mean();frac=pd.DataFrame((A[:,mg].X.toarray()>0),columns=mg).groupby(A.obs.region.to_numpy()).mean()
for i,reg in enumerate(marker_mean.index):
 for j,g in enumerate(mg):scat=ax.scatter(j,i,s=frac.loc[reg,g]*100,c=[marker_mean.loc[reg,g]],vmin=0,vmax=marker_mean.to_numpy().max(),cmap='Reds')
ax.set_xticks(range(len(mg)),mg,rotation=90);ax.set_yticks(range(len(marker_mean)),marker_mean.index);fig.colorbar(scat,ax=ax,label='Mean log1p(CP10K)');ax.set_title('Annotation markers; dot area = detection fraction');save(fig,'Annotation_marker_bubble')
fig,ax=plt.subplots(figsize=(6,4.6))
for i,c in enumerate(sorted(A.obs.region.unique())):
 ix=A.obs.region.to_numpy()==c;ax.scatter(*A.obsm['X_umap_allHVG'][ix].T,s=3,label=c,rasterized=True)
ax.set(xlabel='UMAP 1',ylabel='UMAP 2',title='All-HVG embedding sensitivity');ax.legend(bbox_to_anchor=(1,1));save(fig,'UMAP_allHVG_sensitivity')
for key in ['region','sample','time','leiden_0.3','leiden_0.5','leiden_0.8']:
 fig,ax=plt.subplots(figsize=(6,4.6));cats=sorted(A.obs[key].astype(str).unique()); colors=plt.get_cmap('tab20').colors
 for i,c in enumerate(cats):ix=A.obs[key].astype(str).to_numpy()==c;ax.scatter(*A.obsm['X_umap'][ix].T,s=3,c=[colors[i%20]],label=c,rasterized=True)
 ax.set(xlabel='UMAP 1',ylabel='UMAP 2',title=f'Spatial spots: {key}');ax.legend(markerscale=3,bbox_to_anchor=(1,1));save(fig,'UMAP_'+key)
fig,axs=plt.subplots(2,5,figsize=(15,6)); regions=sorted(A.obs.region.unique()); palette={r:plt.get_cmap('tab10')(i) for i,r in enumerate(regions)}
for ax,sm in zip(axs.flat,sample_order):
 ix=A.obs['sample'].to_numpy()==sm;im,scale=images[sm];xy=A.obsm['spatial'][ix]*scale
 if im is not None:ax.imshow(im)
 for rg in regions:
  j=A.obs.loc[ix,'region'].to_numpy()==rg;ax.scatter(xy[j,0],xy[j,1],s=5,color=palette[rg],label=rg,alpha=.75,rasterized=True)
 if im is None:ax.invert_yaxis();ax.set_aspect('equal')
 ob=A.obs.loc[ix].iloc[0];ax.set_title(f'{ob.donor} {ob.time}'+(' [coords only]' if im is None else ''));ax.set_axis_off()
handles,labels=axs.flat[0].get_legend_handles_labels();fig.legend(handles,labels,loc='lower center',ncol=len(regions));save(fig,'Spatial_regions')
# Complete selected functional memberships projected for interpretation; no new signature learning.
sp=[];setscores={}
for pathway,rr in members.groupby('pathway'):
 gs=[g for g in sorted(set(rr.gene_symbol)) if g in A.var_names]
 if not gs:continue
 val=np.asarray(A[:,gs].X.mean(axis=1)).ravel();setscores[pathway]=val
 ng=[g for g in gs if g not in annot_genes]; noann=np.asarray(A[:,ng].X.mean(axis=1)).ravel() if ng else np.full(A.n_obs,np.nan)
 for sm in A.obs['sample'].unique():
  for rg in ['whole']+regions:
   ix=A.obs['sample'].to_numpy()==sm
   if rg!='whole':ix &= A.obs.region.to_numpy()==rg
   if ix.any():sp.append(dict(sample=sm,donor=A.obs.loc[ix,'donor'].iloc[0],time=A.obs.loc[ix,'time'].iloc[0],region=rg,pathway=pathway,n_spots=int(ix.sum()),n_members=len(gs),mean_log_expression=float(val[ix].mean()),mean_without_annotation=float(noann[ix].mean())))
write(pd.DataFrame(sp),O/'functional_localization_descriptive.tsv')
themes=['HALLMARK_OXIDATIVE_PHOSPHORYLATION','HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION','REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION','REACTOME_COLLAGEN_FORMATION','REACTOME_LAMININ_INTERACTIONS']
for gene in ['NDUFS2','PDLIM3']:
 if gene in A.var_names:setscores[gene]=A[:,gene].X.toarray().ravel();themes.append(gene)
for name in themes:
 if name not in setscores:continue
 values=setscores[name];lo,hi=np.nanmin(values),np.nanmax(values);fig,axs=plt.subplots(2,5,figsize=(15,6))
 for ax,sm in zip(axs.flat,sample_order):
  ix=A.obs['sample'].to_numpy()==sm;im,scale=images[sm];xy=A.obsm['spatial'][ix]*scale
  if im is not None:ax.imshow(im)
  sca=ax.scatter(xy[:,0],xy[:,1],c=values[ix],vmin=lo,vmax=hi,cmap='viridis',s=6,alpha=.85,rasterized=True)
  if im is None:ax.invert_yaxis();ax.set_aspect('equal')
  ob=A.obs.loc[ix].iloc[0];ax.set_title(f'{ob.donor} {ob.time}'+(' [coords only]' if im is None else ''));ax.set_axis_off()
 fig.colorbar(sca,ax=list(axs.flat),shrink=.6,label='Mean log1p(CP10K)' if name not in ['NDUFS2','PDLIM3'] else 'log1p(CP10K)');fig.suptitle(name.replace('_',' '),fontsize=10);save(fig,'Spatial_'+name)
write(pd.DataFrame(figures),O/'figure_manifest.tsv');A.write_h5ad(R/'objects/spatial_annotated.h5ad',compression='gzip');(O/'COMPLETE.json').write_text(json.dumps({'spots':A.n_obs,'genes':A.n_vars,'donors':5,'figures':len(figures),'annotation':'putative marker-supported enriched regions; no pure cell claim'},indent=2));print('SPATIAL_COMPLETE',flush=True)
