"""Aggregate donor and spot inputs on their published grouping and measurement scales."""
import csv
import re
from collections import defaultdict
from statistics import mean, median

def clean(v):
    if not isinstance(v,str):
        return v
    return (re.sub(r'(?<=exclude_)[A-Za-z]+[0-9]+(?=_image_sensitivity)', 'one_pair', v).replace('exclude_one_pair_image_sensitivity', 'omit_one_pair_image_sensitivity')
             .replace('S1_to_S11_book_page','S1_to_S12_book_page')
             .replace('S1–S11','S1–S12'))
def cast(v):
    if v=='NA' or v=='': return None
    if v in ('True','False'):return v=='True'
    try: return float(v) if any(c in v for c in '.eE') else int(v)
    except ValueError: return v
def load_rows(f):
    with f.open(encoding='utf-8-sig',newline='') as stream:
        content=list(csv.reader(stream,delimiter='\t'))
    return content[0],[[cast(v) for v in row] for row in content[1:]]
def grouped(rows,keys,metrics):
    d=defaultdict(list)
    for r in rows: d[tuple(r[k] for k in keys)].append(r)
    result=[]
    for key,rs in sorted(d.items()):
        values=list(key)
        for label,field,stat in metrics:
            xs=[r[field] for r in rs if r[field] is not None]
            values.append(stat(xs) if xs else None)
        result.append(values)
    return list(keys)+[m[0] for m in metrics],result
def update(name,cols,rows,title,source,sn):
    records=[dict(zip(cols,row)) for row in rows]
    def agg(keys,fields,description):
        h,b=grouped(records,keys,fields);return name,description,h,b
    if name=='Donor pair coverage':
        return agg(['cell_type'],[('donors_evaluated','available_pair',len),('available_pairs','available_pair',sum)],'Number of donors and complete pairs by nuclear category.')
    if name=='Donor composition':
        return agg(['cell_type','trained_status'],[('libraries','n_nuclei',len),('pooled_nuclei','n_nuclei',sum),('mean_fraction_per_library','nucleus_fraction',mean)],'Composition by cell class and leg, pooled counts and mean library fraction.')
    if name=='Paired fractions':
        return agg(['cell_type'],[('donor_pairs','difference_pp',len),('mean_difference_pp','difference_pp',mean),('median_difference_pp','difference_pp',median)],'Paired class fraction differences in percentage points, summarised across donors.')
    if name=='Atlas labels':
        j=cols.index('anchor_cell');return name,title,cols[:j]+cols[j+1:],[a[:j]+a[j+1:] for a in rows]
    if name=='Illustrated genes':return 'S12 example genes','Historical three examples in Figure S12a across all original analysis blocks.',cols,rows
    if name=='FUS observed abundance':
        return agg(['fiber'],[('n_observed_before','pre',len),('n_observed_after','post',len),('mean_observed_before','pre',mean),('mean_observed_after','post',mean)],'Observed abundance by fibre and time, including single-time-point observations.')
    if name=='FUS complete pairs':
        return agg(['fiber'],[('complete_pairs','delta',len),('mean_paired_change','delta',mean),('median_paired_change','delta',median)],'Count and summary of paired changes in log2 abundance, by fibre type.')
    if name=='FUS donor influence':
        return agg(['layer','fiber','feature_id'],[('deletions','percent_effect',len),('minimum_effect_pct','percent_effect',min),('maximum_effect_pct','percent_effect',max)],'Range of leave-one-participant-out estimates. Each omitted fit contributes once.')
    if name in ('FUS adjusted coordinates','Donor coordinates'):
        key=next((k for k in ('relation','name') if k in cols),None)
        return agg([key] if key else [],[('paired_observations','donor_id',len)],'Number of complete observations in the plotted adjusted coordinates. See the corresponding figure for the anonymised scatterplot.')
    if name=='Target expression':
        return name,'Measured target RNA changes across donors. Means and medians on the paired log2 CPM scale.',cols[:2]+['n','mean_change','median_change'],[list(a[:2])+[len(y),mean(y),median(y)] for a in rows if (y:=[v for v in a[2:] if v is not None])]
    if name=='Spatial donor means':
        return agg(['time','feature','scope'],[('n_sections','mean',len),('summed_spots','n_spots',sum),('average_section_mean','mean',mean)],'Descriptive summaries by time and region, weighting section means equally.')
    if name=='Slides and coordinates':
        h,b=grouped(records,['time'],[('sections','sample',len),('spots','n_spots',sum),('spots_in_mask','n_if_mask',sum),('outside_low','outside_low',sum),('outside_high','outside_high',sum)])
        return name,'Spatial coverage by time and section count. Retrieve original slide assets from the cohort record.',h+['Public study record'],[r+['https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE270703'] for r in b]
    if name=='Spot expression':
        return agg(['time','region'],[('spot_count','total_counts',len),('mean_library_size','total_counts',mean),('mean_detected_genes','n_genes',mean)],'Spot counts and descriptive QC by time and anatomical category.')
    if name=='File retrieval':
        return name,'Access routes and retrieval in an authorised local archive.',cols,[[k,('The volume inventory records checksums. Large result volumes remain in the research archive. No public DOI has been assigned. See Additional file 9 for aggregate outputs and original source routes.' if k=='Distribution' else v)] for k,v in rows]
    if name=='Historical tables':
        cols=list(cols); a=cols.index('source_relative_file');b=cols.index('archive_member')
        for row in rows:
            if re.search(r'GSM\d+',str(row[a])+str(row[b])):
                row[a]=None;row[b]=None
        title+=' Per-sample filenames are omitted. Use the internal entry key and digest.'
    if name=='Atlas pages':title=title.replace('S1–S11','S1–S12')
    return name,clean(title),cols,rows
