import os
omitted_donor = os.environ["SPATIAL_OMITTED_DONOR"]
from pathlib import Path
import sys,pandas as pd
r=Path(sys.argv[1]); p=r/'results/pseudobulk'; mats=[]; metas=[]
for suffix,scenario in [('primary','primary'),('qc_sensitivity','qc_sensitivity'),('regions','primary'),('regions_qc_sensitivity','qc_sensitivity'),('if_mask_sensitivity','if_mask_sensitivity')]:
 cpath=p/f'counts_{suffix}.tsv';mpath=p/f'metadata_{suffix}.tsv'
 if not cpath.exists():
  if suffix.startswith('regions') or suffix=='if_mask_sensitivity':continue
  raise FileNotFoundError(cpath)
 c=pd.read_csv(cpath,sep='\t',index_col=0);m=pd.read_csv(mpath,sep='\t',dtype={'sample':str,'donor':str})
 assert c.index.is_unique and m['sample'].is_unique
 assert set(m['sample'])==set(c.columns)
 names={s:f'{suffix}__{s}' for s in m['sample']};c=c.rename(columns=names)
 m['sample_id']=m['sample'].map(names);m['donor_id']=m['donor'];m['scenario']=scenario
 mats.append(c);metas.append(m)
 c.index.name='feature_id'
m=metas[0].copy();m=m[m.donor_id!=omitted_donor].copy();c=mats[0][m.sample_id].copy();names={v:f'exclude_{omitted_donor}__'+v for v in m.sample_id};c=c.rename(columns=names);m['sample_id']=m.sample_id.map(names);m['scenario']=f'exclude_{omitted_donor}_image_sensitivity';mats.append(c);metas.append(m)
assert all(set(a.index)==set(mats[0].index) for a in mats), 'Gene universes differ; do not fill missing measurements with zero'
x=pd.concat(mats,axis=1);assert x.index.is_unique
x.insert(0,'gene_symbol',x.index);x.to_csv(p/'counts.tsv',sep='\t',index_label='feature_id')
pd.concat(metas,ignore_index=True).to_csv(p/'samples.tsv',sep='\t',index=False)
print('ADAPTED',x.shape)




