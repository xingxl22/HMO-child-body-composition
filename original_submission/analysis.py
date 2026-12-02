"""Milk exposure models, sampling summaries and assay-limit sensitivity analyses."""
from pathlib import Path
import argparse,json,hashlib,platform,sys
import numpy as np
import pandas as pd
from scipy import stats
from mim_core import STAGES,fit_stage,joint_from_fits,joint_tests,rescale_joint

EXPOSURES=['fl2','fl3','sl6','sl3','LNnT','LNT','sa']
LABELS=dict(zip(EXPOSURES,['2′-FL','3-FL','6′-SL','3′-SL','LNnT','LNT','Free SA']))
OUTCOMES=['z_wfa','z_hfa','z_bfa','PBF','FMI','append_FFMI']
COV1=['age_f','sex_fol']
COV2=COV1+['age_mom_b','bmi_preprg','edu_grad','bw_zscore','delivery_cs']
LIMITS={'fl2':(.4,9.8,10,8000,3.0),'fl3':(5.2,19.8,20,4000,3.7),
        'sl6':(1.,9.9,10,2000,1.2),'sl3':(1.8,9.9,10,2000,1.3),
        'LNnT':(2.8,19.9,20,2000,1.6),'LNT':(2.5,19.7,20,8000,1.4),
        'sa':(.5,5.,5,400,2.4)}

def bh(x):
    a=np.asarray(x,dtype=float);good=np.isfinite(a);out=np.full(a.shape,np.nan)
    if good.any():out[good]=stats.false_discovery_control(a[good],method='bh')
    return out

def save(df,name,out):
    df.to_csv(out/(name+'.csv'),index=False,encoding='utf-8-sig')

def prepare(inputs):
    b=pd.read_excel(inputs/'ds_bc_ana_new4.xlsx',sheet_name='data')
    h=pd.read_excel(inputs/'ds_hmo_sub.xlsx',sheet_name='data')
    assert len(b)==80 and b.sub_ID.is_unique and len(h)==204
    assert not h.duplicated(['sub_ID','stage']).any() and set(h.sub_ID)==set(b.sub_ID)
    assert np.isfinite(h[EXPOSURES]).all().all() and (h[EXPOSURES]>0).all().all()
    b['edu_grad']=b.edum.map({1:0,2:0,3:0,4:1})
    b['delivery_cs']=b.delivery_f.map({1:0,2:1})
    b['height_m']=b.height/100
    b['FMI']=b.BFM/b.height_m**2
    b['append_FFMI']=b[['FFM_ra','FFM_la','FFM_rl','FFM_ll']].sum(axis=1,min_count=4)/b.height_m**2
    assert b.formula.isin([0,1]).all() and b.foodsupp_g.isin([0,1,2]).all()
    assert (b.formula.eq(0)==b.formulam.isna()).all()
    b['formula_time']=np.where(b.formula.eq(1),b.formulam-12,0.)
    b['food_before6']=b.foodsupp_g.eq(0).astype(float)
    b['food_after6']=b.foodsupp_g.eq(2).astype(float)
    b['complete_Model2']=b[COV2].notna().all(axis=1)
    ns=h.groupby('sub_ID').stage.nunique()
    b['n_milk_stages']=b.sub_ID.map(ns)
    d=h[['sub_ID','stage']+EXPOSURES].merge(b,on='sub_ID',validate='many_to_one')
    scales=[]
    for e in EXPOSURES:
        d['log2_'+e]=np.log2(d[e])
        for stage in STAGES:
            ix=d.stage.eq(stage);x=d.loc[ix,'log2_'+e]
            mean=x.mean();sd=x.std(ddof=1)
            d.loc[ix,'zlog_'+e]=(x-mean)/sd
            scales.append(dict(exposure=e,component=LABELS[e],stage=stage,n=len(x),mean_log2=mean,sd_log2=sd))
    return b,h,d,pd.DataFrame(scales)

def descriptive(b,h,d,out):
    counts=[];pairs=[];patterns=[]
    p=pd.crosstab(h.sub_ID,h.stage).reindex(columns=STAGES,fill_value=0).gt(0).astype(int)
    for cohort,ids in [('All80',b.sub_ID),('Model2',b.loc[b.complete_Model2,'sub_ID'])]:
        q=p.loc[ids]
        for k,n in q.sum(axis=1).value_counts().sort_index().items():
            counts.append(dict(cohort=cohort,type='stages_per_child',item=str(k),n=int(n)))
        for stage,n in q.sum().items():counts.append(dict(cohort=cohort,type='milk_by_stage',item=stage,n=int(n)))
        for a in STAGES:
            for c in STAGES:pairs.append(dict(cohort=cohort,stage1=a,stage2=c,n=int((q[a]&q[c]).sum())))
        pp=q.apply(lambda r: ''.join(r.astype(str)),axis=1).value_counts()
        for pattern,n in pp.items():patterns.append(dict(cohort=cohort,pattern_CM_TM_MM_M2_M3=pattern,n=int(n)))
    save(pd.DataFrame(counts),'Sampling_coverage',out);save(pd.DataFrame(pairs),'Sampling_overlap',out)
    save(pd.DataFrame(patterns),'Sampling_patterns',out)
    feeding=[]
    for cohort,x in [('All80',b),('Model2',b[b.complete_Model2])]:
        for var in ['formula','foodsupp_g']:
            for value,n in x[var].value_counts().sort_index().items():
                feeding.append(dict(cohort=cohort,variable=var,category=int(value),n=int(n),percent=100*n/len(x)))
        y=x.loc[x.formula.eq(1),'formulam']
        feeding.append(dict(cohort=cohort,variable='formulam_among_users',category=np.nan,n=len(y),
                            median=y.median(),p25=y.quantile(.25),p75=y.quantile(.75),minimum=y.min(),maximum=y.max()))
    save(pd.DataFrame(feeding),'Feeding_distribution',out)
    low=[];lim=[]
    for e,(lod,loq,lower,upper,rsd) in LIMITS.items():
        lim.append(dict(exposure=e,component=LABELS[e],unit='mg/L milk',LOD=lod,LOQ=loq,
                        calibration_low=lower,calibration_high=upper,validation_matrix_RSD_percent=rsd,
                        source='Chen et al. 2019, doi:10.16429/j.1009-7848.2019.10.028'))
        for cohort,x in [('All80',d),('Model2',d[d.complete_Model2])]:
            for stage in ['All']+STAGES:
                xx=x if stage=='All' else x[x.stage.eq(stage)]
                vals=xx[e]
                low.append(dict(cohort=cohort,component=LABELS[e],exposure=e,stage=stage,n=len(xx),
                                below_LOD=int(vals.lt(lod).sum()),below_LOQ=int(vals.lt(loq).sum()),
                                above_published_calibration=int(vals.gt(upper).sum()),
                                minimum=float(vals.min()),maximum=float(vals.max())))
    save(pd.DataFrame(lim),'Assay_method_limits',out);save(pd.DataFrame(low),'Low_value_audit',out)
    # Audit actual classification without altering the provided Secretor variable.
    earliest=h.assign(stage_order=h.stage.map(dict(zip(STAGES,range(5))))).sort_values('stage_order').drop_duplicates('sub_ID')
    a=earliest[['sub_ID','stage','fl2']].merge(b[['sub_ID','Secretor','complete_Model2','n_milk_stages']],on='sub_ID')
    a['earliest_rule_status']=a.fl2.ge(200).astype(int)
    a['provided_agrees_earliest_rule']=a.Secretor.eq(a.earliest_rule_status)
    hh=d.copy();hh['threshold_status']=hh.fl2.ge(200).astype(int)
    hh['agrees_provided']=hh.threshold_status.eq(hh.Secretor)
    statuses=hh.groupby('sub_ID').threshold_status.agg(['min','max','count'])
    a=a.merge(statuses,left_on='sub_ID',right_index=True)
    a['cross_stage_discordance']=a['min'].ne(a['max'])
    summary=[]
    for cohort,aa in [('All80',a),('Model2',a[a.complete_Model2])]:
        for stage in STAGES:
            z=aa[aa.stage.eq(stage)]
            summary.append(dict(cohort=cohort,section='earliest_stage',item=stage,n=len(z),
                                provided_secretor=int(z.Secretor.sum()),earliest_rule_disagreement=int((~z.provided_agrees_earliest_rule).sum())))
        repeated=aa[aa['count'].ge(2)]
        summary.append(dict(cohort=cohort,section='repeated_consistency',item='Any cross-stage crossing of fixed 200 mg/L',
                            n=len(repeated),discordant=int(repeated.cross_stage_discordance.sum())))
    for stage,x in hh.groupby('stage',sort=False):
        summary.append(dict(cohort='All80',section='stage_vs_provided',item=stage,n=len(x),
                            discordant=int((~x.agrees_provided).sum())))
    save(pd.DataFrame(summary),'Secretor_audit_summary',out)
    return a

def milk_models(b,d,scales,out,models=None,scales_to_report=None):
    model_specs={
      'Model1':(COV1,np.ones(len(d),dtype=bool),EXPOSURES),
      'Model1_matched':(COV1,d.complete_Model2,EXPOSURES),
      'Model2':(COV2,np.ones(len(d),dtype=bool),EXPOSURES),
      'Model2_bfeeding':(COV2+['bfeeding'],np.ones(len(d),dtype=bool),EXPOSURES),
      'Model2_feeding':(COV2+['formula','formula_time','food_before6','food_after6'],np.ones(len(d),dtype=bool),EXPOSURES),
      'Model2_repeated':(COV2,d.n_milk_stages.ge(2),EXPOSURES),
      'Model2_secretor':(COV2,d.Secretor.eq(1),['fl2']),
      'Model2_LOQ':(COV2,np.ones(len(d),dtype=bool),EXPOSURES),
    }
    if models is not None:model_specs={k:v for k,v in model_specs.items() if k in models}
    if scales_to_report is None:scales_to_report=['within_stage_SD','per_doubling']
    rows=[];joints=[];covs=[]
    for model,(cov,mask,exposures) in model_specs.items():
        for e in exposures:
            xx=d.loc[mask].copy()
            if model=='Model2_LOQ':xx=xx[xx[e].ge(LIMITS[e][1])]
            sd=scales[scales.exposure.eq(e)].set_index('stage').loc[STAGES,'sd_log2'].to_numpy()
            for y in OUTCOMES:
                fits=[]
                for stage,ss in zip(STAGES,sd):
                    ds=xx[xx.stage.eq(stage)]
                    f=fit_stage(ds,y,'zlog_'+e,cov);fits.append(f)
                    direct=fit_stage(ds,y,'log2_'+e,cov)
                    assert np.isclose(f.beta/ss,direct.beta,rtol=1e-8,atol=1e-10)
                    assert np.isclose(f.p,direct.p,rtol=1e-8,atol=1e-10)
                    rows.append(dict(model=model,exposure=e,component=LABELS[e],outcome=y,stage=stage,n=f.n,
                      beta_SD=f.beta,se_SD=f.se,CI_low_SD=f.low,CI_high_SD=f.high,p=f.p,
                      beta_doubling=f.beta/ss,se_doubling=f.se/ss,CI_low_doubling=f.low/ss,CI_high_doubling=f.high/ss,
                      n_parameters=f.parameters,df_residual=f.df,max_leverage=f.max_leverage,max_Cooks_D=f.max_cook))
                beta,V,G,N,correction=joint_from_fits(fits,'HC3')
                raw,Vraw=rescale_joint(beta,V,sd)
                p0=None
                for scale,bb,vv in [('within_stage_SD',beta,V),('per_doubling',raw,Vraw)]:
                    jt=joint_tests(bb,vv,G)
                    if p0 is not None:assert np.isclose(jt['p_any'],p0,rtol=1e-8,atol=1e-10)
                    p0=jt['p_any']
                    if scale not in scales_to_report:continue
                    joints.append(dict(model=model,scale=scale,component=LABELS[e],exposure=e,outcome=y,n_children=G,
                                       n_milk_records=N,inference='HC3 influence, child G/(G-1)',correction=correction,
                                       **dict(zip(['n_'+s for s in STAGES],[f.n for f in fits])),**jt))
                    for i,s in enumerate(STAGES):
                        for j,t in enumerate(STAGES):covs.append(dict(model=model,scale=scale,exposure=e,outcome=y,
                                                                    stage_row=s,stage_col=t,covariance=vv[i,j]))
        print('Completed',model,flush=True)
    stage=pd.DataFrame(rows);joint=pd.DataFrame(joints)
    stage['q_BH30_component']=stage.groupby(['model','exposure']).p.transform(bh)
    for col,q in [('p_any','q_any'),('p_difference','q_difference'),('p_avg','q_avg')]:
        joint[q]=joint.groupby(['model','scale'])[col].transform(bh)
    joint['BH_family_size']=joint.groupby(['model','scale']).p_any.transform('size')
    save(stage,'Milk_stage_results',out);save(joint,'Milk_MIM_results',out);save(pd.DataFrame(covs),'Milk_joint_covariance',out)
    return stage,joint

def validate_original(stage,joint,inputs,out):
    ref=inputs/'reference_results'
    checks=[]
    if not ref.exists():return checks
    a=pd.read_csv(ref/'Stage_results.csv');a=a.merge(stage,on=['model','exposure','outcome','stage'],validate='one_to_one',suffixes=('_old','_new'))
    assert len(a)==630
    for old,new in [('beta','beta_SD'),('se_HC3','se_SD'),('ci_low','CI_low_SD'),('ci_high','CI_high_SD'),('p_raw','p'),('n','n'),('beta_per_doubling','beta_doubling')]:
        oc=old+'_old' if old in stage.columns else old
        nc=new+'_new' if new in pd.read_csv(ref/'Stage_results.csv').columns else new
        error=float(np.max(np.abs(a[oc]-a[nc])))
        assert error<1e-7,(old,error)
        checks.append(dict(check='Original 630 stages: '+old,max_abs_error=error,passed=True))
    j=pd.read_csv(ref/'MIM_joint.csv').merge(joint[joint.scale.eq('within_stage_SD')],on=['model','exposure','outcome'],suffixes=('_old','_new'),validate='one_to_one')
    assert len(j)==126
    for old,new in [('p_any_stage','p_any'),('p_stage_difference','p_difference'),('avg_beta','avg_beta'),('avg_ci_low','avg_low'),('avg_ci_high','avg_high'),('p_avg','p_avg')]:
        oc=old+'_old' if old in joint.columns else old
        nc=new+'_new' if new in pd.read_csv(ref/'MIM_joint.csv').columns else new
        error=float(np.max(np.abs(j[oc]-j[nc])))
        assert error<1e-7,(old,error)
        checks.append(dict(check='Original 126 joint models: '+old,max_abs_error=error,passed=True))
    save(pd.DataFrame(checks),'Original_reproduction_checks',out)
    return checks

def alpha_models(b,h,scales,inputs,out,scales_to_report=None):
    af=inputs/'Alpha_indices_72.csv'
    if not af.exists():return False
    alpha=pd.read_csv(af)
    if scales_to_report is None:scales_to_report=['within_stage_SD','per_doubling']
    metrics=['Observed_ASVs','Shannon','Simpson_1_minus_D']
    assert len(alpha)==72 and alpha.sub_ID.is_unique and set(alpha.sub_ID).issubset(set(b.sub_ID))
    # Preserve the previously implemented microbiome-specific median replacement.
    b=b.copy();median=b.bmi_preprg.median();b['bmi_preprg']=b.bmi_preprg.fillna(median)
    d=h[['sub_ID','stage']+EXPOSURES].merge(b,on='sub_ID',validate='many_to_one')
    for metric in metrics:
        alpha['std_'+metric]=(alpha[metric]-alpha[metric].mean())/alpha[metric].std(ddof=1)
    d=d.merge(alpha[['sub_ID']+['std_'+m for m in metrics]],on='sub_ID',validate='many_to_one')
    assert len(d)==191 and d.sub_ID.nunique()==72
    for e in EXPOSURES:
        d['log2_'+e]=np.log2(d[e])
        for s in STAGES:
            sc=scales[scales.exposure.eq(e)&scales.stage.eq(s)].iloc[0]
            ix=d.stage.eq(s);d.loc[ix,'zlog_'+e]=(d.loc[ix,'log2_'+e]-sc.mean_log2)/sc.sd_log2
    rows=[];joints=[];covs=[]
    for metric in metrics:
        for e in EXPOSURES:
            sd=scales[scales.exposure.eq(e)].set_index('stage').loc[STAGES,'sd_log2'].to_numpy()
            fits=[fit_stage(d[d.stage.eq(s)],'std_'+metric,'zlog_'+e,COV2) for s in STAGES]
            beta,V,G,N,correction=joint_from_fits(fits,'CR1')
            raw,Vraw=rescale_joint(beta,V,sd)
            for scale,bb,vv in [('within_stage_SD',beta,V),('per_doubling',raw,Vraw)]:
                if scale not in scales_to_report:continue
                jt=joint_tests(bb,vv,G)
                joints.append(dict(metric=metric,component=LABELS[e],exposure=e,scale=scale,n_children=G,n_milk_records=N,
                                   inference='CR1 child-cluster',correction=correction,**jt))
                for i,(s,fit) in enumerate(zip(STAGES,fits)):
                    se=np.sqrt(vv[i,i]);crit=stats.t.ppf(.975,G-1)
                    rows.append(dict(metric=metric,component=LABELS[e],exposure=e,scale=scale,stage=s,n=fit.n,
                                     beta=bb[i],se=se,CI_low=bb[i]-crit*se,CI_high=bb[i]+crit*se,
                                     p=2*stats.t.sf(abs(bb[i]/se),G-1)))
                    for j,t in enumerate(STAGES):covs.append(dict(metric=metric,exposure=e,scale=scale,stage_row=s,stage_col=t,covariance=vv[i,j]))
    st=pd.DataFrame(rows);jo=pd.DataFrame(joints)
    for p,q in [('p_any','q_any_BH21'),('p_difference','q_difference_BH21')]:jo[q]=jo.groupby('scale')[p].transform(bh)
    save(st,'Alpha_MIM_stage',out);save(jo,'Alpha_MIM_joint',out);save(pd.DataFrame(covs),'Alpha_joint_covariance',out)
    return True

