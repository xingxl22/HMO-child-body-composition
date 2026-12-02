"""Independent normal-equation/stacked-sandwich and BH checks."""
from pathlib import Path
import argparse,json,sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"original_submission"))
import numpy as np
import pandas as pd
from scipy import linalg,stats
from analysis import prepare,COV1,COV2,EXPOSURES,OUTCOMES,STAGES,LIMITS

def manual_bh(p):
    p=np.asarray(p);order=np.argsort(p);n=len(p)
    adjusted=np.minimum.accumulate((p[order]*n/np.arange(1,n+1))[::-1])[::-1]
    out=np.empty(n);out[order]=np.minimum(adjusted,1)
    return out

def main():
    p=argparse.ArgumentParser();p.add_argument('--inputs',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
    a=p.parse_args();b,h,d,scales=prepare(a.inputs)
    s=pd.read_csv(a.out/'Milk_stage_results.csv');j=pd.read_csv(a.out/'Milk_MIM_results.csv')
    cv=pd.read_csv(a.out/'Milk_joint_covariance.csv')
    covs={'Model1':COV1,'Model1_matched':COV1,'Model2':COV2,'Model2_bfeeding':COV2+['bfeeding'],
          'Model2_feeding':COV2+['formula','formula_time','food_before6','food_after6'],
          'Model2_repeated':COV2,'Model2_secretor':COV2,'Model2_LOQ':COV2}
    def subset(model,e):
        x=d.copy()
        if model=='Model1_matched':x=x[x.complete_Model2]
        if model=='Model2_repeated':x=x[x.n_milk_stages.ge(2)]
        if model=='Model2_secretor':x=x[x.Secretor.eq(1)]
        if model=='Model2_LOQ':x=x[x[e].ge(LIMITS[e][1])]
        return x
    max_beta=max_se=max_V=max_P=0.
    for (model,e,y),target in s.groupby(['model','exposure','outcome'],sort=False):
        cov=covs[model];x=subset(model,e)
        blocks=[];ys=[];ids=[]
        for stage in STAGES:
            z=x[x.stage.eq(stage)].dropna(subset=[y,'zlog_'+e]+cov)
            X=np.c_[np.ones(len(z)),z['zlog_'+e],z[cov]];X[:,2:]-=X[:,2:].mean(axis=0)
            Y=z[y].to_numpy();bread=np.linalg.inv(X.T@X);coef=bread@X.T@Y
            residual=Y-X@coef;hat=np.einsum('ij,jk,ik->i',X,bread,X)
            V=bread@(X.T@(((residual/(1-hat))**2)[:,None]*X))@bread
            tt=target[target.stage.eq(stage)].iloc[0]
            max_beta=max(max_beta,abs(coef[1]-tt.beta_SD));max_se=max(max_se,abs(np.sqrt(V[1,1])-tt.se_SD))
            blocks.append(X);ys.append(Y);ids.extend(z.sub_ID.tolist())
        Z=linalg.block_diag(*blocks);Y=np.concatenate(ys)
        B=np.linalg.inv(Z.T@Z);coef=B@Z.T@Y;residual=Y-Z@coef
        hat=np.einsum('ij,jk,ik->i',Z,B,Z)
        scores=Z*(residual/(1-hat))[:,None]
        U=pd.DataFrame(scores).groupby(np.asarray(ids),sort=True).sum().to_numpy()
        G=len(U);VV=B@U.T@U@B*G/(G-1)
        k=blocks[0].shape[1];idx=np.arange(5)*k+1;VV=VV[np.ix_(idx,idx)];bb=coef[idx]
        wanted=cv.query('model==@model and exposure==@e and outcome==@y and scale=="within_stage_SD"')
        ref=wanted.pivot(index='stage_row',columns='stage_col',values='covariance').loc[STAGES,STAGES].to_numpy()
        max_V=max(max_V,np.max(np.abs(VV-ref)))
        jt=j.query('model==@model and exposure==@e and outcome==@y and scale=="within_stage_SD"').iloc[0]
        for C,col in [(np.eye(5),'p_any'),(np.c_[-np.ones(4),np.eye(4)],'p_difference')]:
            z=C@bb;q=len(C);F=float(z@np.linalg.solve(C@VV@C.T,z)/q)
            max_P=max(max_P,abs(stats.f.sf(F,q,G-1)-jt[col]))
    assert max_beta<1e-7 and max_se<1e-7 and max_V<1e-7 and max_P<1e-7
    for key,g in s.groupby(['model','exposure']):
        assert len(g)==30 and np.allclose(g.q_BH30_component,manual_bh(g.p),atol=1e-13)
    for key,g in j.groupby(['model','scale']):
        for pc,qc in [('p_any','q_any'),('p_difference','q_difference'),('p_avg','q_avg')]:
            assert np.allclose(g[qc],manual_bh(g[pc]),atol=1e-13)
    report={'stage_rows_independently_checked':len(s),'joint_models_independently_checked':len(j)//2,
            'max_abs_stage_beta_error':max_beta,'max_abs_stage_SE_error':max_se,'max_abs_joint_covariance_error':max_V,
            'max_abs_joint_P_error':max_P,'BH30_group_checks':len(s.groupby(['model','exposure'])),
            'all_checks_passed':True}
    (a.out/'independent_validation.json').write_text(json.dumps(report,indent=2))
    print(json.dumps(report,indent=2))

if __name__=='__main__':main()
