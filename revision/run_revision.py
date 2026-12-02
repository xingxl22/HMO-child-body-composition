"""Run models on a common log2 scale and the revision sensitivity analyses."""
import argparse,hashlib,json,platform,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'original_submission'))
from analysis import prepare,descriptive,milk_models,alpha_models,save,validate_original

p=argparse.ArgumentParser()
p.add_argument('--inputs',type=Path,required=True)
p.add_argument('--out',type=Path,required=True)
a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
b,h,d,scales=prepare(a.inputs)
save(scales,'Exposure_scales',a.out)
audit=descriptive(b,h,d,a.out)
stage,joint=milk_models(b,d,scales,a.out)
alpha_run=alpha_models(b,h,scales,a.inputs,a.out)
checks=validate_original(stage,joint,Path(__file__).resolve().parents[1]/'original_submission',a.out)
summary={'children':len(b),'milk_records':len(h),
    'main_children':int(b.complete_Model2.sum()),'main_records':int(d.complete_Model2.sum()),
    'repeated_children':int((b.complete_Model2&b.n_milk_stages.ge(2)).sum()),
    'secretor_main_children':int((b.complete_Model2&b.Secretor.eq(1)).sum()),
    'earliest_rule_disagreements':int((~audit.provided_agrees_earliest_rule).sum()),
    'stage_rows':len(stage),'joint_models':len(joint)//2,
    'alpha_models_run':alpha_run,'original_checks':checks,
    'python':platform.python_version(),
    'input_sha256':{n:hashlib.sha256((a.inputs/n).read_bytes()).hexdigest()
        for n in ['ds_bc_ana_new4.xlsx','ds_hmo_sub.xlsx']}}
(a.out/'Run_summary.json').write_text(json.dumps(summary,indent=2))
print(json.dumps({k:v for k,v in summary.items() if k not in ['input_sha256','original_checks']},indent=2))
