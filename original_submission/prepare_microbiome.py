"""Build bacterial ASV counts, eligible taxon tables and the microbiota covariates."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from analysis import prepare,OUTCOMES

p=argparse.ArgumentParser();p.add_argument('--inputs',type=Path,required=True)
p.add_argument('--out',type=Path,required=True);a=p.parse_args()
a.out.mkdir(parents=True,exist_ok=True)
b,h,_,scales=prepare(a.inputs)
f=pd.read_csv(a.inputs/'featureTable.sample.total.absolute.txt',sep='\t')
tax=pd.read_csv(a.inputs/'feature.tax_assignments.txt',sep='\t',index_col=0)
mapping=pd.read_csv(a.inputs/'Sample_ID_mapping.csv')
assert len(mapping)==72 and mapping.sample_id.is_unique and mapping.sub_ID.is_unique
samples=mapping.sample_id.tolist();ids=f.iloc[:,0].astype(str)
assert ids.is_unique and tax.index.is_unique and set(ids)==set(tax.index)
X=f[samples].to_numpy(float)
assert np.isfinite(X).all() and (X>=0).all() and (X==np.floor(X)).all()
lineages=tax.loc[ids,'taxonomy'].fillna('')
keep=lineages.str.startswith('k__Bacteria;') & ~lineages.str.contains('mitochondria|chloroplast',case=False)
counts=pd.DataFrame(X[keep.to_numpy()].astype('int64'),index=ids[keep.to_numpy()],columns=samples)
lineages=lineages.loc[counts.index];lib=counts.sum()
assert len(counts)==3442 and lib.min()>60000
counts.index.name='feature_id';counts.to_csv(a.out/'Bacterial_ASV_counts.csv')
for level,rank,prefix in [('genus',6,'G'),('family',5,'F')]:
    def lineage(t):
        parts=str(t).strip(';').split(';');tag='g__' if level=='genus' else 'f__'
        if len(parts)>=rank and parts[rank-1].startswith(tag) and len(parts[rank-1])>3:
            return ';'.join(parts[:rank])
        return 'Unassigned_'+level
    group=lineages.map(lineage)
    names=group.str.split(';').str[-1].str[3:]
    assigned=~names.str.contains('uncultured|unclassified|unidentified|unknown|ambiguous|metagenome',case=False,na=False)
    if level=='family':group=group.where(assigned,'Unassigned_family')
    allcounts=counts.groupby(group.to_numpy()).sum().sort_index()
    names=allcounts.index.to_series().map(lambda t:t.split(';')[-1][3:] if not t.startswith('Unassigned') else t)
    assigned=~names.str.contains('uncultured|unclassified|unidentified|unknown|ambiguous|metagenome|Unassigned',case=False)
    catalog=pd.DataFrame({'lineage':allcounts.index,level:names.to_numpy(),
        'n_detected':(allcounts>0).sum(axis=1).to_numpy(),
        'mean_relative':allcounts.div(lib,axis=1).mean(axis=1).to_numpy()})
    catalog['prevalence']=catalog.n_detected/72
    catalog['eligible']=assigned.to_numpy() & catalog.prevalence.ge(.30) & catalog.mean_relative.ge(.0001)
    start=1 if level=='genus' else 0
    catalog[level+'_id']=[f'{prefix}{i:03d}' for i in range(start,start+len(catalog))]
    allcounts.index=catalog[level+'_id'];allcounts.index.name=level+'_id'
    eligible=allcounts.loc[catalog.loc[catalog.eligible,level+'_id']]
    assert len(eligible)==(70 if level=='genus' else 34)
    catalog.to_csv(a.out/(level.title()+'_filtering.csv'),index=False)
    eligible.to_csv(a.out/('Eligible_'+level+'_counts.csv'))
# The taxon prevalence filter is not used for diversity or Bray-Curtis calculations.
b['bmi_preprg']=b.bmi_preprg.fillna(b.bmi_preprg.median())
child=mapping.merge(b,on='sub_ID',validate='one_to_one')
for y in OUTCOMES:child['z_'+y]=(child[y]-child[y].mean())/child[y].std(ddof=1)
child.to_csv(a.out/'Child_analysis_data.csv',index=False)
long=h.merge(child,on='sub_ID',validate='many_to_one')
assert len(long)==191
long.to_csv(a.out/'Milk_analysis_long.csv',index=False)
scales.to_csv(a.out/'Exposure_scales.csv',index=False)
# Reference percentiles are external age- and sex-specific values, not sample quantiles.
ref=a.inputs/'PBF_reference_values.csv'
if ref.exists():
    q=child.merge(pd.read_csv(ref),on='sub_ID',validate='one_to_one')
    assert len(q)==72 and q[['P50_percent','P90_percent']].notna().all().all()
    q=q[q.PBF.ge(q.P90_percent)|q.PBF.lt(q.P50_percent)].copy()
    q['high']=q.PBF.ge(q.P90_percent).astype(int)
    assert len(q)==52 and q.high.sum()==15
    q.to_csv(a.out/'Grouped_PBF_metadata.csv',index=False)
