from pathlib import Path
import sys,gzip,json
import anndata as ad
import pandas as pd,numpy as np
from PIL import Image
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(sys.argv[1]);A=ad.read_h5ad(R/'objects/spatial_annotated.h5ad');mask=pd.read_csv(R/'results/spatial/if_mask_spots.tsv',sep='\t').set_index('spot_id').loc[A.obs_names,'if_mask_keep'].to_numpy();members=pd.read_csv(R/'metadata/display_membership.tsv',sep='\t');files=pd.read_csv(R/'metadata/spatial_files.tsv',sep='\t');rows=[]
plt.rcParams.update({'font.size':9,'axes.titlesize':10,'xtick.labelsize':8,'ytick.labelsize':8,'pdf.fonttype':42,'svg.fonttype':'none'})
order=[A.obs.loc[(A.obs.donor==d)&(A.obs.time==t),'sample'].iloc[0] for t in ['PRE','POST'] for d in sorted(A.obs.donor.unique())]
for name,g in members.groupby('pathway'):
 gs=A.var_names.intersection(g.gene_symbol);values=np.asarray(A[:,gs].X.mean(axis=1)).ravel()
 for sm in order:
  ix=(A.obs['sample'].to_numpy()==sm)&mask;ob=A.obs.loc[ix].iloc[0];rows.append(dict(sample=sm,donor=ob.donor,time=ob.time,pathway=name,n_spots=int(ix.sum()),mean_log_expression=float(values[ix].mean())))
 if name not in ['HALLMARK_OXIDATIVE_PHOSPHORYLATION','REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION']:continue
 fig,axs=plt.subplots(2,5,figsize=(15,6));lo,hi=values[mask].min(),values[mask].max()
 for ax,sm in zip(axs.flat,order):
  pre=files.loc[(files.GSM==sm)&files.file.str.contains('_matrix.mtx'),'file'].iloc[0].removesuffix('matrix.mtx.gz');im=np.asarray(Image.open(gzip.open(R/'raw'/(pre+'tissue_lowres_image.png.gz'))));sf=json.load(gzip.open(R/'raw'/(pre+'scalefactors_json.json.gz')))['tissue_lowres_scalef'];ix=(A.obs['sample'].to_numpy()==sm)&mask;xy=A.obsm['spatial'][ix]*sf;ax.imshow(im);p=ax.scatter(xy[:,0],xy[:,1],c=values[ix],s=5,cmap='viridis',vmin=lo,vmax=hi,alpha=.8,rasterized=True);ob=A.obs.loc[ix].iloc[0];ax.set_title(f'{ob.donor} {ob.time}');ax.set_axis_off()
 fig.colorbar(p,ax=list(axs.flat),shrink=.6,label='Mean log1p(CP10K)');fig.suptitle(name.replace('_',' ')+'\nIF-only optical ROI sensitivity (not ground truth)',fontsize=10)
 for ext in ['png','pdf','svg']:fig.savefig(R/f'figures/spatial/IF_ROI_{name}.{ext}',dpi=220,bbox_inches='tight')
 plt.close(fig)
pd.DataFrame(rows).to_csv(R/'results/spatial/if_mask_functional_means.tsv',sep='\t',index=False)
