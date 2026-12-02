"""Reproduce the original milk models using within-stage SD exposure increments."""
import argparse,json
from pathlib import Path
from analysis import prepare,milk_models,alpha_models,save,validate_original

p=argparse.ArgumentParser()
p.add_argument('--inputs',type=Path,required=True)
p.add_argument('--out',type=Path,required=True)
a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
b,h,d,scales=prepare(a.inputs)
save(scales,'Exposure_scales',a.out)
stage,joint=milk_models(b,d,scales,a.out,
    models=['Model1','Model2','Model2_bfeeding'],scales_to_report=['within_stage_SD'])
alpha_run=alpha_models(b,h,scales,a.inputs,a.out,scales_to_report=['within_stage_SD'])
checks=validate_original(stage,joint,Path(__file__).resolve().parent,a.out)
(a.out/'Run_summary.json').write_text(json.dumps({
    'children':len(b),'milk_records':len(h),'stage_rows':len(stage),
    'joint_models':len(joint),'alpha_models_run':alpha_run,
    'original_checks':checks},indent=2))
