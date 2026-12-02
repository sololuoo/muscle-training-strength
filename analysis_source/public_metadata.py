"""Build local-only design tables from public GEO records and the E-MTAB-15009 SDRF."""
from pathlib import Path
from collections import defaultdict,Counter
import argparse,csv,gzip,io,re,json,sys,hashlib,urllib.parse
HERE=Path(__file__).resolve().parent
def soft(p):
    raw=p.read_bytes()
    if raw[:2]==b'\x1f\x8b':raw=gzip.decompress(raw)
    records={}
    for entry in raw.decode('utf-8-sig').split('^SAMPLE = ')[1:]:
        lines=entry.splitlines()
        record={'files':[]}
        for line in lines[1:]:
            if line.startswith('^'):break
            if line.startswith('!Sample_title = '):record['title']=line.split(' = ',1)[1]
            elif line.startswith('!Sample_characteristics_ch1 = '):
                key,_,value=line.split(' = ',1)[1].partition(': ');record[key.lower()]=value
            elif re.match(r'!Sample_supplementary_file(?:_\d+)? = ',line):
                url=line.split(' = ',1)[1].replace('ftp://','https://',1)
                if url.startswith('https://'):record['files'].append(url)
        records[lines[0].strip()]=record
    return records
def save(p,rows):
    p.parent.mkdir(exist_ok=True,parents=True)
    with p.open('w',newline='',encoding='utf-8') as fp:
        w=csv.DictWriter(fp,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
def paired(rows):
    groups=defaultdict(list)
    for row in rows:groups[row['donor_id']].append(row)
    pairs=[sorted(xs,key=lambda x:x['timepoint']!='pre') for xs in groups.values() if sorted(x['timepoint'] for x in xs)==['post','pre']]
    return [row for xs in sorted(pairs,key=lambda x:x[0]['sample_id']) for row in xs]
def training(st,rec,root):
    rows=[]
    for gsm,m in sorted(rec.items()):
        title=m['title'];time='';study={'study_id':st,'sample_id':gsm}
        if st=='GSE157585':
            if m.get('study arm')!='plaPRT' or m.get('biopsy') not in ('1','3'):continue
            column=title.split(':')[0];person=column.split('_')[1];time='pre' if m['biopsy']=='1' else 'post'
            row=dict(**study,donor_id=st+'::'+person,timepoint=time,week='0' if time=='pre' else '16',group='placebo_resistance_training',batch=m['batch'],cohort_role='target_train',source_matrix_column=column)
        elif st=='GSE97084':
            if m.get('exercise type')!='Resistance':continue
            code=title.split()[0];mat=re.fullmatch(r'(\d+)([AB])',code)
            if mat is None:continue
            time={'A':'pre','B':'post'}[mat[2]];age=m['age']
            row=dict(**study,donor_id=st+'::'+mat[1],timepoint=time,group=age+' Resistance',age_group=age,cohort_role='target_train',source_matrix_column='s_'+code+'-180_GeneCount',identity_basis='RNA coding supported by author Pataky2023 Data S1 paired A/B columns for RT; no clinical force ID bridge')
        else:
            if m.get('supplement')!='placebo / no supplement' or m.get('received training')!='yes':continue
            group=m.get('group','')
            if group.startswith('Frail'):arm='frail_placebo'
            elif group.startswith('Healthy older'):arm='healthy_placebo'
            else:continue
            time='post' if 'after training' in group else 'pre'
            row=dict(**study,donor_id=st+'::'+m['subjectid'],timepoint=time,group=arm,age=m['age (yrs)'],sex=m['sex'],cohort_role='target_train',source_matrix_column=gsm,eligibility='CONSISTENT_PLACEBO_ELIGIBLE')
        rows.append(row)
    if st=='GSE117525':
        for arm in ('frail_placebo','healthy_placebo'):save(root/'training/design'/f'{st}_{arm}.tsv',paired([r for r in rows if r['group']==arm]))
    else:save(root/'training/design'/(st+('_RT18.tsv' if st=='GSE97084' else '_placebo.tsv')),paired(rows))
def expression(st,records,root):
    rows=[]
    for gsm,m in sorted(records.items()):
        t=m['title']
        if st=='GSE137832':
            match=re.fullmatch(r'(\d+)[AD]_(Concurrent|Endurance|Resistance)_(Pre|Post)',t)
            if not match:continue
            rows.append(dict(sample_id=gsm,donor_id=match[1],timepoint=match[3].lower(),arm={'Concurrent':'CET','Resistance':'RES','Endurance':'END'}[match[2]]))
        elif st=='GSE167186':
            if not t.startswith('X_') or m.get('group') not in {'Old Healthy','Sarcopenia'}:continue
            rows.append(dict(sample_id=gsm,donor_id=st+'::'+t,timepoint='baseline',matrix_column=t))
        else:
            if st=='GSE184951':
                match=re.fullmatch(r'Sample (\d+) (pre|post) treatment',t,re.I)
                if not match:continue
                person,time=match[1],match[2]
            else:
                match=re.fullmatch(r'(?:Muscle|Muslce), (Pre|Post)-training, (\d+)',t)
                if not match:continue
                time,person=match[1],match[2]
            rows.append(dict(sample_id=gsm,donor_id=st+'::'+person,timepoint=time.lower(),matrix_column=gsm))
    if st=='GSE208639':
        # Column order of samples in the frozen count matrix, expressed as indices
        # in the accession-sorted set of eligible GEO muscle samples.
        rows=[rows[k] for k in (2,3,14,15,12,13,0,1,16,17,10,11,8,9,6,7,4,5)]
    save(root/'config'/f'{st}_sample_keys.tsv',rows)
def atlas(path,root):
    entries={}
    with path.open(encoding='utf-8-sig') as f:
        for m in csv.DictReader(f,delimiter='\t'):
            file=m['Derived Array Data File']
            donor,clinical,leg,trained,*_=file.split('_')
            lib=m['Source Name'].replace(' ','_')
            entries[lib]=dict(sample_id=lib,donor_id=donor,leg=leg,trained_status=trained,disease_group=('T2D' if clinical=='Diabetes' else clinical),filename=file,ENA_SAMPLE=m['Comment[ENA_SAMPLE]'])
    save(root/'nuclei/config/samples.tsv',[entries[k] for k in sorted(entries)])
    return [v['filename'] for v in entries.values()]
def build_metadata(root,raw):
    records={}
    for f in raw.glob('GSE*.soft'):
        st=f.name.split('.')[0];records[st]=soft(f)
        if st in ('GSE97084','GSE157585','GSE117525'):training(st,records[st],root)
        elif st in ('GSE137832','GSE167186','GSE184951','GSE208639'):expression(st,records[st],root)
    sdrf=raw/'E-MTAB-15009.sdrf.txt';atlas_names=atlas(sdrf,root) if sdrf.exists() else []
    paths={name:'https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/009/E-MTAB-15009/Files/'+urllib.parse.quote(name) for name in atlas_names}
    for rec in records.values():
        paths.update({urllib.parse.unquote(url.split('/')[-1]):url for d in rec.values() for url in d['files']})
    checks=json.loads((root/'config/input_fingerprints.json').read_text())
    all_sources=json.loads((root/'config/study_sources.json').read_text())
    for name,url in sorted(paths.items()):
        key=hashlib.sha256(name.encode()).hexdigest()
        if key in checks:all_sources.append(dict(file=name,urls=[url],**checks[key]))
    (root/'config/public_inputs.json').write_text(json.dumps(all_sources,indent=2)+'\n')
    if 'GSE270703' in records:
        slides=[dict(GSM=k,title=v['title'],url=u,file=urllib.parse.unquote(u.split('/')[-1])) for k,v in sorted(records['GSE270703'].items()) for u in v['files']]
        if slides:save(root/'spatial/slides.tsv',slides)
    return len(checks),len(all_sources)
if __name__=='__main__':
    sys.exit("Use prepare.py --work-dir DIRECTORY [--metadata-cache DIRECTORY] to write local metadata into a separate working copy.")

