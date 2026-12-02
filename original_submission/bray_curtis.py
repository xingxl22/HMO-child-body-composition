"""Distance-based Model 2 tests with 9999 reduced-model residual permutations."""
import numpy as np
import pandas as pd
from pathlib import Path
from scipy.spatial.distance import pdist, squareform
from scipy.stats import false_discovery_control

import argparse
p=argparse.ArgumentParser();p.add_argument('--microbiome',type=Path,required=True)
p.add_argument('--out',type=Path,required=True);args=p.parse_args()
source=args.microbiome;args.out.mkdir(parents=True,exist_ok=True)
data = pd.read_csv(source/'Child_analysis_data.csv').set_index('sample_id')
ids = data.index

counts = pd.read_csv(source/'Bacterial_ASV_counts.csv',index_col=0).loc[:,ids].T.to_numpy()
assert len(ids)==72 and ids.is_unique
distance=squareform(pdist(counts/counts.sum(axis=1,keepdims=True),'braycurtis'))
pd.DataFrame(distance,index=ids,columns=ids).to_csv(args.out/'Bray_Curtis_distances.csv')
n = len(ids)
center = np.eye(n)-1/n
kernel = -0.5*center@(distance**2)@center
eig, vectors = np.linalg.eigh(kernel)
keep = abs(eig)>1e-12
coordinates = vectors[:,keep]*np.sqrt(abs(eig[keep]))
sign = np.sign(eig[keep])
total = np.trace(kernel)
covars = ['age_f','sex_fol','age_mom_b','bmi_preprg','edu_grad','bw_zscore','delivery_cs']
base = np.column_stack([np.ones(n),data[covars]])
rng = np.random.default_rng(20261103)
permutations = np.array([rng.permutation(n) for _ in range(9999)])

def test(reduced, added):
    full = np.column_stack([reduced,added])
    assert np.linalg.matrix_rank(full)==full.shape[1]
    q, _ = np.linalg.qr(full)
    k = reduced.shape[1]
    df1, df2 = full.shape[1]-k, n-full.shape[1]
    residual = coordinates-q[:,:k]@(q[:,:k].T@coordinates)
    def sums(y):
        proj = q.T@y
        term = (proj[...,k:,:]**2*sign).sum(axis=(-2,-1))
        error = ((y-q@proj)**2*sign).sum(axis=(-2,-1))
        return term,error
    term,error = sums(residual)
    assert np.isclose(term,np.trace(q[:,k:].T@kernel@q[:,k:]))
    assert np.isclose(error,total-np.trace(q.T@kernel@q))
    observed = (term/df1)/(error/df2)
    exceed = 0
    for start in range(0,len(permutations),128):
        ss, rss = sums(residual[permutations[start:start+128]])
        assert np.all(rss>0)
        exceed += ((ss/df1)/(rss/df2)>=observed-1e-12).sum()
    return observed,(exceed+1)/(len(permutations)+1),term/total

rows=[]
for outcome in ['z_wfa','z_hfa','z_bfa','PBF','FMI','append_FFMI']:
    x=data[outcome].to_numpy()
    a,b,c=np.quantile(x,[.1,.5,.9])
    hinge=lambda knot: np.maximum(x-knot,0)**3
    nonlinear=(hinge(a)-(c-a)/(c-b)*hinge(b)+(b-a)/(c-b)*hinge(c))/(c-a)**2
    overall=test(base,np.column_stack([x,nonlinear]))
    curvature=test(np.column_stack([base,x]),nonlinear)
    rows.append([outcome,n,a,b,c,*overall,*curvature])
out=pd.DataFrame(rows,columns=['outcome','n','P10','P50','P90','F_overall','p_overall','R2_overall','F_nonlinear','p_nonlinear','R2_nonlinear'])
for test_name in ['overall','nonlinear']:
    out['q_'+test_name]=false_discovery_control(out['p_'+test_name])
out.to_csv(args.out/'Bray_outcomes.csv',index=False)

# Stage-specific milk terms use the same reduced-model residual permutations.
D=pd.DataFrame(distance,index=ids,columns=ids)
milk=pd.read_csv(source/'Milk_analysis_long.csv')
rng=np.random.default_rng(20261103);rows=[]
for stage in ['CM','TM','MM','M2','M3']:
    d=milk.loc[milk.stage.eq(stage)].copy();n=len(d)
    dist=D.loc[d.sample_id,d.sample_id].to_numpy()
    center=np.eye(n)-1/n;kernel=-.5*center@(dist**2)@center
    eig,vectors=np.linalg.eigh(kernel);coordinates=vectors*np.sqrt(abs(eig))
    sign=np.sign(eig);total=np.trace(kernel)
    permutations=np.array([rng.permutation(n) for _ in range(9999)])
    base=np.column_stack([np.ones(n),d[covars]])
    for exposure in ['fl2','fl3','sl3','sl6','LNT','LNnT','sa']:
        F,p,R2=test(base,np.log2(d[exposure].to_numpy()))
        rows.append(dict(stage=stage,exposure=exposure,n=n,F=F,df1=1,df2=n-9,R2=R2,p=p))
result=pd.DataFrame(rows);result['q']=false_discovery_control(result.p)
result.to_csv(args.out/'Bray_milk.csv',index=False)
