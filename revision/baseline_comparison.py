"""Compare baseline characteristics of retained and lost participants."""
import argparse
from pathlib import Path
import pandas as pd
from scipy import stats

p=argparse.ArgumentParser();p.add_argument('--baseline',type=Path,required=True)
p.add_argument('--out',type=Path,required=True);a=p.parse_args()
d=pd.read_csv(a.baseline)
assert len(d)==233 and d.sub_ID.is_unique and d.retained.isin([0,1]).all() and d.retained.sum()==80
rows=[]
continuous=['age_mom_b','bmi_preprg','weight_add','age_ges','weight_baby','bw_zscore']
for v in continuous:
    x=d.loc[d.retained.eq(1),v].dropna();y=d.loc[d.retained.eq(0),v].dropna()
    H,p=stats.kruskal(x,y)
    rows.append(dict(variable=v,test='Kruskal-Wallis',n_retained=len(x),n_lost=len(y),
        median_retained=x.median(),p25_retained=x.quantile(.25),p75_retained=x.quantile(.75),
        median_lost=y.median(),p25_lost=y.quantile(.25),p75_lost=y.quantile(.75),statistic=H,p=p))
for v in ['maternal_college','paternal_college','parity_f2','delivery_f','Secretor','sex_fol']:
    q=d.dropna(subset=[v]);table=pd.crosstab(q.retained,q[v]).reindex(index=[1,0])
    chi,p,df,_=stats.chi2_contingency(table,correction=False)
    rows.append(dict(variable=v,test='Pearson chi-square',n_retained=int(table.loc[1].sum()),
        n_lost=int(table.loc[0].sum()),statistic=chi,df=df,p=p))
a.out.parent.mkdir(parents=True,exist_ok=True)
pd.DataFrame(rows).to_csv(a.out,index=False)
