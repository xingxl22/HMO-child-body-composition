"""Participant summaries, milk summaries, Spearman correlations and HC3 regressions."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from analysis import prepare,EXPOSURES,OUTCOMES,STAGES

PREDICTORS=['age_mom_b','bmi_preprg','edu_grad','weight_add','parity_f2',
    'sex_fol','age_ges','bw_zscore','delivery_cs','Secretor','bfeeding_6m',
    'age_f','other_carer','outdoor_hours']

def regression(d,y,predictors):
    q=d.dropna(subset=[y]+predictors)
    X=np.column_stack([np.ones(len(q)),q[predictors]]).astype(float)
    Y=q[y].to_numpy(float);n,k=X.shape
    assert np.linalg.matrix_rank(X)==k and n>k
    Q,R=np.linalg.qr(X);coef=np.linalg.solve(R,Q.T@Y)
    invR=np.linalg.inv(R);bread=invR@invR.T
    u=(Y-X@coef)/(1-(Q**2).sum(axis=1))
    V=bread@(X.T@(X*u[:,None]**2))@bread
    se=np.sqrt(np.diag(V));crit=stats.t.ppf(.975,n-k)
    return [dict(outcome=y,predictor=v,beta=coef[i],se_HC3=se[i],
        ci_low=coef[i]-crit*se[i],ci_high=coef[i]+crit*se[i],
        p_raw=2*stats.t.sf(abs(coef[i]/se[i]),n-k),n=n,
        df_residual=n-k,n_parameters=k) for i,v in enumerate(predictors,1)]

def corr(x,y):
    q=pd.concat([x,y],axis=1).dropna()
    r,p=stats.spearmanr(q.iloc[:,0],q.iloc[:,1])
    return dict(n=len(q),rho=r,p=p)

def main():
    p=argparse.ArgumentParser();p.add_argument('--inputs',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    b,h,d,_=prepare(a.inputs)
    b['bfeeding_6m']=b.bfeeding/6
    b['other_carer']=b.guarder_g.map({1:0,2:1})
    b['outdoor_hours']=b.outdoor_min_day/60
    continuous={'age_mom_b':'mean_sd','bmi_preprg':'median_iqr','weight_add':'mean_sd',
        'age_ges':'median_iqr','bw_zscore':'mean_sd','bfeeding':'median_iqr',
        'age_f':'mean_sd','outdoor_min_day':'median_iqr'}
    rows=[]
    for v,display in continuous.items():
        x=b[v].dropna();rows.append(dict(variable=v,n=len(x),display=display,
            mean=x.mean(),sd=x.std(ddof=1),median=x.median(),p25=x.quantile(.25),p75=x.quantile(.75)))
    for v in ['edum','parity_f2','sex_fol','delivery_f','Secretor','guarder_g']:
        x=b[v].dropna()
        if v=='edum':x=x.replace({1:2})
        for level,n in x.value_counts().sort_index().items():
            rows.append(dict(variable=v,level=level,n=int(n),available_n=len(x),percent=100*n/len(x)))
    pd.DataFrame(rows).to_csv(a.out/'Participant_characteristics.csv',index=False)
    rows=[]
    for s in STAGES:
        for e in EXPOSURES:
            x=h.loc[h.stage.eq(s),e];rows.append(dict(stage=s,exposure=e,n=len(x),
                median=x.median(),p25=x.quantile(.25),p75=x.quantile(.75)))
    pd.DataFrame(rows).to_csv(a.out/'Milk_concentration_summaries.csv',index=False)
    complete=b.dropna(subset=PREDICTORS+OUTCOMES).copy()
    assert len(complete)==75
    rows=[]
    for model in ['Univariable','Mutually_adjusted']:
        for y in OUTCOMES:
            if model=='Univariable':
                for x in PREDICTORS:rows.extend(dict(model=model,**r) for r in regression(complete,y,[x]))
            else:rows.extend(dict(model=model,**r) for r in regression(complete,y,PREDICTORS))
    pd.DataFrame(rows).to_csv(a.out/'Characteristics_models.csv',index=False)
    rows=[dict(predictor=x,outcome=y,**corr(b[x],b[y])) for x in PREDICTORS for y in OUTCOMES]
    pd.DataFrame(rows).to_csv(a.out/'Characteristics_correlations.csv',index=False)
    rows=[dict(stage=s,exposure=e,outcome=y,**corr(d.loc[d.stage.eq(s),e],d.loc[d.stage.eq(s),y]))
        for s in STAGES for e in EXPOSURES for y in OUTCOMES]
    pd.DataFrame(rows).to_csv(a.out/'Milk_outcome_correlations.csv',index=False)

if __name__=='__main__':main()
