"""Unmodified official-coordinate overlay and IF-only tissue-mask sensitivity."""
from pathlib import Path
import sys,json,gzip
import numpy as np,pandas as pd
import anndata as ad
from PIL import Image
from scipy.ndimage import binary_fill_holes,binary_closing,label
def threshold_otsu(x):
 h,e=np.histogram(x.ravel(),bins=256,range=(0,1));centers=(e[:-1]+e[1:])/2;w=np.cumsum(h);s=np.cumsum(h*centers);tot=w[-1];valid=(w>0)&(w<tot);v=np.zeros(256);v[valid]=(s[-1]*w[valid]-s[valid]*tot)**2/(w[valid]*(tot-w[valid]));return centers[np.argmax(v)]
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(sys.argv[1]);A=ad.read_h5ad(R/'objects/spatial_counts.h5ad');files=pd.read_csv(R/'metadata/spatial_files.tsv',sep='\t');records=[];ret=np.zeros(A.n_obs,bool)
plt.rcParams.update({'font.size':9,'axes.titlesize':10,'xtick.labelsize':8,'ytick.labelsize':8,'pdf.fonttype':42,'svg.fonttype':'none'})
for sm,rr in files.groupby('GSM'):
 fn=rr.loc[rr.file.str.contains('matrix.mtx'),'file'].iloc[0];prefix=fn.removesuffix('matrix.mtx.gz');raw=np.asarray(Image.open(gzip.open(R/'raw'/(prefix+'tissue_lowres_image.png.gz'))));assert raw.dtype==np.uint8 and raw.ndim==3 and raw.shape[2]>=3;img=raw.astype(float)/255;sf=json.load(gzip.open(R/'raw'/(prefix+'scalefactors_json.json.gz')))
 # Use red+green fiber IF, excluding blue nuclei/fiducials. Pixels chosen independently of RNA.
 bright=img[:,:,:2].max(axis=2);threshold=float(threshold_otsu(bright));initial=bright>threshold;closed=binary_closing(initial,structure=np.ones((7,7)));filled=binary_fill_holes(closed);cc,n=label(filled);sizes=np.bincount(cc.ravel());sizes[0]=0;assert n>0 and sizes.max()>0,f'No foreground ROI {sm}';mask=cc==sizes.argmax();Image.fromarray(mask.astype(np.uint8)*255).save(R/f'results/spatial/IF_mask_{sm}.png')
 ix=A.obs['sample'].to_numpy()==sm;xy=A.obsm['spatial'][ix]*sf['tissue_lowres_scalef'];coord=np.rint(xy).astype(int);inside=(coord[:,0]>=0)&(coord[:,0]<img.shape[1])&(coord[:,1]>=0)&(coord[:,1]<img.shape[0]);take=np.zeros(len(xy),bool);take[inside]=mask[coord[inside,1],coord[inside,0]];ret[np.where(ix)[0]]=take
 fig,axs=plt.subplots(1,3,figsize=(12,4));axs[0].imshow(img);axs[0].scatter(xy[:,0],xy[:,1],s=3,facecolors='none',edgecolors='yellow',linewidths=.3);axs[0].set_title(sm+' official coordinates')
 axs[1].imshow(mask,cmap='gray');axs[1].scatter(xy[take,0],xy[take,1],s=2,color='cyan');axs[1].set_title('IF-only mask; exploratory sensitivity')
 axs[2].imshow(img);lib=A.obs.loc[ix,'total_counts'].to_numpy();sc=axs[2].scatter(xy[:,0],xy[:,1],c=np.log10(lib+1),s=3,cmap='magma');fig.colorbar(sc,ax=axs[2],label='log10(UMI+1)');axs[2].set_title('RNA counts\nOfficial coordinates unchanged')
 for ax in axs:ax.set_aspect('equal');ax.set_xlabel('Scaled official column');ax.set_ylabel('Scaled official row')
 for ext in ['png','pdf','svg']:fig.savefig(R/f'figures/spatial/Image_diagnostic_{sm}.{ext}',dpi=220,bbox_inches='tight')
 plt.close(fig);records.append(dict(sample=sm,n_primary=int(ix.sum()),n_if_mask=int(take.sum()),fraction_retained=float(take.mean()),otsu_redgreen=threshold,closing_kernel_px=7,component='largest filled connected component',outside_canvas=int((~inside).sum())))
pd.DataFrame(records).to_csv(R/'results/spatial/if_mask_qc.tsv',sep='\t',index=False)
pd.DataFrame({'spot_id':A.obs_names,'if_mask_keep':ret}).to_csv(R/'results/spatial/if_mask_spots.tsv',sep='\t',index=False)
cols={};meta=[]
for sm in A.obs['sample'].unique():
 ix=(A.obs['sample'].to_numpy()==sm)&ret
 if not ix.any():continue
 cols[sm]=np.asarray(A.layers['counts'][ix].sum(axis=0)).ravel().astype(np.int64);ob=A.obs.loc[ix].iloc[0];meta.append(dict(sample=sm,donor=ob.donor,time=ob.time,region='whole',n_spots=int(ix.sum())))
pd.DataFrame(cols,index=A.var_names).rename_axis('gene_symbol').to_csv(R/'results/pseudobulk/counts_if_mask_sensitivity.tsv',sep='\t');pd.DataFrame(meta).to_csv(R/'results/pseudobulk/metadata_if_mask_sensitivity.tsv',sep='\t',index=False)
print(pd.DataFrame(records).to_string(index=False))
