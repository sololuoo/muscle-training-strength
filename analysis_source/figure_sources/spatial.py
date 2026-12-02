"""Extract slide coordinates, mask summaries, scales and model estimates for Figure 6."""
from pathlib import Path
import sys, json, gzip, hashlib, importlib.util
import numpy as np
import pandas as pd
import anndata as ad
from PIL import Image

import argparse
import shutil
p=argparse.ArgumentParser(description=__doc__)
p.add_argument("--spatial",required=True,type=Path)
p.add_argument("--render-inputs",required=True,type=Path)
a=p.parse_args()
OLD=a.spatial
S=a.render_inputs/"source_data/fig6"
S.mkdir(parents=True,exist_ok=True)
def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()
def write(df,name):df.to_csv(S/name,sep='\t',index=False)
A=ad.read_h5ad(OLD/'objects/spatial_annotated.h5ad')
assert A.shape==(7674,18058),A.shape
assert A.obs_names.is_unique and A.var_names.is_unique
obs=A.obs.copy().reset_index(names='spot_id')
obs['x_fullres']=A.obsm['spatial'][:,0]
obs['y_fullres']=A.obsm['spatial'][:,1]
assert np.allclose(obs.x_fullres,obs.px_col) and np.allclose(obs.y_fullres,obs.px_row)
mask=pd.read_csv(OLD/'results/spatial/if_mask_spots.tsv',sep='\t')
obs=obs.merge(mask,on='spot_id',validate='one_to_one',how='left')
assert obs.if_mask_keep.notna().all()
genes=['NDUFS2','PDLIM3']
members=pd.read_csv(OLD/'metadata/display_membership.tsv',sep='\t')
themes=['HALLMARK_OXIDATIVE_PHOSPHORYLATION','HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION','REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION','REACTOME_COLLAGEN_FORMATION','REACTOME_LAMININ_INTERACTIONS']
coverage=[]
for g in genes:
    assert g in A.var_names,g
    values=np.asarray(A[:,g].X.toarray()).ravel()
    cnt=np.asarray(A.layers['counts'][:,A.var_names.get_loc(g)].toarray()).ravel()
    reconstructed=np.log1p(cnt/obs.total_counts.to_numpy()*10000)
    assert np.allclose(values,reconstructed,rtol=1e-6,atol=1e-6),g
    obs[g]=values
    coverage.append(dict(feature=g,n_resource=1,n_measured=1,scale='log1p(CP10K)',min=float(values.min()),max=float(values.max())))
for name in themes:
    listed=sorted(set(members.loc[members.pathway==name,'gene_symbol']))
    measured=[g for g in listed if g in A.var_names]
    assert measured,name
    obs[name]=np.asarray(A[:,measured].X.mean(axis=1)).ravel()
    coverage.append(dict(feature=name,n_resource=len(listed),n_measured=len(measured),scale='mean member log1p(CP10K)',min=float(obs[name].min()),max=float(obs[name].max())))
files=pd.read_csv(OLD/'metadata/spatial_files.tsv',sep='\t')
slides=[]; provenance=[]
for sample,g in obs.groupby('sample',sort=True):
    rr=files[files.GSM==sample]
    prefix=rr.loc[rr.file.str.contains('_matrix.mtx.gz'),'file'].iloc[0].removesuffix('matrix.mtx.gz')
    sfpath=OLD/'raw'/(prefix+'scalefactors_json.json.gz')
    sf=json.load(gzip.open(sfpath,'rt'))
    lp=OLD/'raw'/(prefix+'tissue_lowres_image.png.gz')
    hp=OLD/'raw'/(prefix+'tissue_hires_image.png.gz')
    with Image.open(gzip.open(lp)) as im:lw,lh=im.size
    with Image.open(gzip.open(hp)) as im:hw,hh=im.size
    x=g.x_fullres.to_numpy()*sf['tissue_lowres_scalef']; y=g.y_fullres.to_numpy()*sf['tissue_lowres_scalef']
    xh=g.x_fullres.to_numpy()*sf['tissue_hires_scalef']; yh=g.y_fullres.to_numpy()*sf['tissue_hires_scalef']
    inside=(x>=0)&(x<lw)&(y>=0)&(y<lh)
    insideh=(xh>=0)&(xh<hw)&(yh>=0)&(yh<hh)
    obs.loc[g.index,'x_lowres']=x;obs.loc[g.index,'y_lowres']=y
    obs.loc[g.index,'inside_canvas']=inside
    # 55 um is the nominal Visium capture-spot diameter. This is not image pixel metadata.
    um_per_lowpx=55/(sf['spot_diameter_fullres']*sf['tissue_lowres_scalef'])
    sm=dict(sample=sample,donor=str(g.donor.iloc[0]),time=str(g.time.iloc[0]),n_spots=len(g),n_if_mask=int(g.if_mask_keep.sum()),lowres_file=lp.name,hires_file=hp.name,scale_low=sf['tissue_lowres_scalef'],scale_high=sf['tissue_hires_scalef'],spot_diameter_fullres=sf['spot_diameter_fullres'],spot_diameter_lowpx=sf['spot_diameter_fullres']*sf['tissue_lowres_scalef'],um_per_lowpx=um_per_lowpx,width_low=lw,height_low=lh,width_high=hw,height_high=hh,outside_low=int((~inside).sum()),outside_high=int((~insideh).sum()),display_mode='IF_overlay' if inside.all() and insideh.all() else 'coordinates_only')
    slides.append(sm)
    for p in [lp,hp,sfpath]:provenance.append(dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p)))
slides=pd.DataFrame(slides)
assert len(slides)==10 and slides.donor.nunique()==5
assert slides.groupby('donor').time.apply(lambda z:set(z)=={'PRE','POST'}).all()
assert slides.outside_low.sum()==135
valid=[d for d,g in slides.groupby('donor') if (g.display_mode=='IF_overlay').all()]
hero=sorted(valid)[0]
# The selection is registration/ID based; no expression or statistical result is consulted.
summary=[]
for sample,g in obs.groupby('sample'):
    for feature in genes+themes:
        for scope in ['all_spots','IF_ROI']:
            z=g if scope=='all_spots' else g[g.if_mask_keep]
            summary.append(dict(sample=sample,donor=str(g.donor.iloc[0]),time=str(g.time.iloc[0]),feature=feature,scope=scope,n_spots=len(z),mean=float(z[feature].mean()),median=float(z[feature].median())))
summary=pd.DataFrame(summary)
gene_results=pd.read_csv(OLD/'results/statistics/all_gene_results.tsv',sep='\t')
whole=gene_results[gene_results.region=='whole']
families=whole.groupby('scenario').size().rename('n_tested_family').reset_index()
selected=whole[whole.gene_symbol.isin(genes)].merge(families,on='scenario',validate='many_to_one')
write(obs,'spatial_spot_plot_sources.tsv')
write(slides,'spatial_slides_and_coordinate_bounds.tsv')
write(pd.DataFrame(coverage),'spatial_feature_coverage_and_scales.tsv')
write(summary,'spatial_donor_descriptive_means.tsv')
write(selected,'spatial_existing_gene_model_results.tsv')
write(families,'spatial_existing_gene_family_sizes.tsv')
write(pd.DataFrame(provenance),'spatial_input_provenance.tsv')

(S/"IF").mkdir(exist_ok=True)
for image in (OLD/"raw").glob("*_tissue_lowres_image.png.gz"):
    shutil.copyfile(image,S/"IF"/image.name)
