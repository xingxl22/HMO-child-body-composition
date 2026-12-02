"""Model 2 restricted cubic splines for three diversity indices and six outcomes."""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from analysis import COV2,OUTCOMES,bh

METRICS=['Observed_ASVs','Shannon','Simpson_1_minus_D']

def basis(x,knots):
    a,b,c=knots;hinge=lambda t:np.maximum(x-t,0)**3
    return np.column_stack([x,(hinge(a)-(c-a)/(c-b)*hinge(b)+(b-a)/(c-b)*hinge(c))/(c-a)**2])

def main():
    p=argparse.ArgumentParser();p.add_argument('--microbiome',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    d=pd.read_csv(a.microbiome/'Child_analysis_data.csv').merge(
        pd.read_csv(a.microbiome/'Alpha_indices_72.csv'),on=['sample_id','sub_ID'],validate='one_to_one')
    assert len(d)==72 and not d[METRICS+OUTCOMES+COV2].isna().any().any()
    rows=[];pred=[];fits={}
    C=d[COV2].to_numpy(float);C=(C-C.mean(axis=0))/C.std(axis=0,ddof=1)
    for metric in METRICS:
        raw=d[metric].to_numpy();mean=raw.mean();sd=raw.std(ddof=1)
        knots=np.quantile(raw,[.1,.5,.9]);k=(knots-mean)/sd
        B=basis((raw-mean)/sd,k);X=np.column_stack([np.ones(len(d)),B,C])
        assert np.linalg.matrix_rank(X)==X.shape[1]
        Q,R=np.linalg.qr(X);invR=np.linalg.inv(R);bread=invR@invR.T;df=len(d)-X.shape[1]
        grid=np.unique(np.r_[np.linspace(raw.min(),raw.max(),241),np.median(raw)])
        contrast=basis((grid-mean)/sd,k)-basis(np.array([(np.median(raw)-mean)/sd]),k)
        for y in OUTCOMES:
            Y=d[y].to_numpy();ysd=Y.std(ddof=1);Y=(Y-Y.mean())/ysd
            beta=np.linalg.solve(R,Q.T@Y);u=(Y-X@beta)/(1-(Q**2).sum(axis=1))
            V=bread@(X.T@(X*u[:,None]**2))@bread
            def test(idx):
                z=beta[idx];W=V[np.ix_(idx,idx)];F=z@np.linalg.solve(W,z)/len(idx)
                return float(F),float(stats.f.sf(F,len(idx),df))
            Fo,po=test([1,2]);Fn,pn=test([2])
            rows.append(dict(metric=metric,outcome=y,n=len(d),F_overall_HC3=Fo,p_overall_HC3=po,
                F_nonlinear_HC3=Fn,p_nonlinear_HC3=pn))
            delta=contrast@beta[1:3];se=np.sqrt(np.einsum('ij,jk,ik->i',contrast,V[1:3,1:3],contrast))
            crit=stats.t.ppf(.975,df)
            pred.extend(dict(metric=metric,outcome=y,alpha_raw=x,difference_SD_vs_median=z,
                CI_low_SD=z-crit*s,CI_high_SD=z+crit*s) for x,z,s in zip(grid,delta,se))
            fits[metric+'__'+y]=dict(knots_raw=knots.tolist(),alpha_mean=mean,alpha_sd=sd,
                beta=beta.tolist(),cov_HC3=V.tolist(),df=df,outcome_sd=ysd)
    result=pd.DataFrame(rows)
    result['q_overall_BH18']=bh(result.p_overall_HC3)
    result['q_nonlinear_BH18']=bh(result.p_nonlinear_HC3)
    result.to_csv(a.out/'Alpha_RCS.csv',index=False)
    pd.DataFrame(pred).to_csv(a.out/'Alpha_RCS_prediction_grid.csv',index=False)
    (a.out/'Alpha_RCS_fits.json').write_text(json.dumps(fits,indent=2))

if __name__=='__main__':main()
