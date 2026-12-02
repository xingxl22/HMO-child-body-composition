"""Stage-specific OLS and joint inference for repeated exposures, single outcomes.

Milk-outcome inference reproduces the original stage-HC3 influence calculation.
Milk-alpha inference retains its original CR1 child-cluster covariance estimator.
The estimators are stated separately; changing scale never changes an estimator.
"""
from dataclasses import dataclass
import numpy as np
import pandas as pd
from scipy import linalg, stats

STAGES = ['CM','TM','MM','M2','M3']

@dataclass
class StageFit:
    ids: np.ndarray
    beta: float
    se: float
    low: float
    high: float
    p: float
    n: int
    parameters: int
    df: int
    influence_hc3: np.ndarray
    influence_hc0: np.ndarray
    max_leverage: float
    max_cook: float
    condition: float

def fit_stage(data, outcome, exposure_col, covariates):
    """OLS; exposure is column 1. Missing outcome/exposure/covariates are excluded."""
    d=data.dropna(subset=[outcome,exposure_col]+covariates).copy()
    if d.sub_ID.duplicated().any():
        raise ValueError('More than one observation per child in this stage')
    X=np.column_stack([np.ones(len(d)),d[exposure_col],d[covariates]]).astype(float)
    y=d[outcome].to_numpy(float)
    # Center all nuisance columns, including dummies, without changing slopes.
    X[:,2:]-=X[:,2:].mean(axis=0)
    n,k=X.shape
    Q,R=linalg.qr(X,mode='economic')
    rank=np.linalg.matrix_rank(R)
    if rank!=k or n<=k+3:
        raise ValueError(f'Not estimable: n={n}, parameters={k}, rank={rank}')
    coef=linalg.solve_triangular(R,Q.T@y)
    invR=linalg.solve_triangular(R,np.eye(k))
    bread=invR@invR.T
    residual=y-X@coef
    hat=np.sum(Q**2,axis=1)
    if hat.max()>=.999:
        raise ValueError('Near-unit leverage')
    u0=(X@bread[:,1])*residual
    u3=u0/(1-hat)
    se=np.linalg.norm(u3);df=n-k;crit=stats.t.ppf(.975,df)
    cook=residual**2/(k*(residual@residual/df))*hat/(1-hat)**2
    return StageFit(d.sub_ID.to_numpy(),float(coef[1]),float(se),float(coef[1]-crit*se),
                    float(coef[1]+crit*se),float(2*stats.t.sf(abs(coef[1]/se),df)),
                    n,k,df,u3,u0,float(hat.max()),float(cook.max()),float(np.linalg.cond(X)))

def joint_from_fits(fits, inference='HC3'):
    """Return coefficients and their five-by-five child-level covariance matrix."""
    terms=[]
    for stage,fit in zip(STAGES,fits):
        u=fit.influence_hc3 if inference=='HC3' else fit.influence_hc0
        terms.append(pd.Series(u,index=fit.ids,name=stage))
    U=pd.concat(terms,axis=1).fillna(0).sort_index()
    G=len(U);N=sum(f.n for f in fits);K=sum(f.parameters for f in fits)
    correction=G/(G-1)
    if inference=='CR1':correction*=(N-1)/(N-K)
    elif inference!='HC3':raise ValueError(inference)
    V=U.to_numpy().T@U.to_numpy()*correction
    if np.linalg.eigvalsh(V).min()<=0:
        raise ValueError('Joint covariance is not positive definite')
    return np.array([f.beta for f in fits]),V,G,N,correction

def joint_tests(beta,V,G):
    """Wald F joint-zero/equal-slopes tests and a secondary equal-weight mean."""
    def test(C):
        z=C@beta;W=C@V@C.T;q=len(z)
        if np.linalg.matrix_rank(W)!=q:raise ValueError('Singular Wald contrast')
        F=float(z@linalg.solve(W,z,assume_a='pos')/q)
        return F,float(stats.f.sf(F,q,G-1))
    Fa,pa=test(np.eye(5))
    Fd,pd_=test(np.column_stack([-np.ones(4),np.eye(4)]))
    a=np.ones(5)/5;avg=float(a@beta);se=float(np.sqrt(a@V@a));tcrit=stats.t.ppf(.975,G-1)
    return dict(F_any=Fa,p_any=pa,F_difference=Fd,p_difference=pd_,df_joint=5,
                df_difference=4,df_den=G-1,avg_beta=avg,avg_se=se,
                avg_low=avg-tcrit*se,avg_high=avg+tcrit*se,
                p_avg=float(2*stats.t.sf(abs(avg/se),G-1)))

def rescale_joint(beta,V,sd):
    """From beta per fixed within-stage SD to beta per one log2-unit (doubling)."""
    invsd=1/np.asarray(sd)
    return beta*invsd,V*invsd[:,None]*invsd[None,:]
