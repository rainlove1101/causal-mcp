from pathlib import Path
import sys,json,subprocess,hashlib
import pandas as pd,numpy as np
ROOT=Path(__file__).resolve().parents[2];OUT=Path(__file__).parent/'qa/r_coloc_grid';OUT.mkdir(exist_ok=True)
PRIVATE=ROOT.parent/'mr_platform/results/sourcev5_v0112_validation_20261128'
p=subprocess.run(['Rscript',str(Path(__file__).with_suffix('.R')),str(ROOT),str(PRIVATE)],capture_output=True,text=True)
(OUT/'run.log').write_text(p.stdout+p.stderr,encoding='utf8');p.check_returncode()
ref=pd.read_csv(OUT/'r_posteriors.csv');py=pd.read_csv(Path(__file__).parent/'qa/molecular/prior_grid.csv')
keys=['gene','p12','sd_prior1','sd_prior2'];joined=py.merge(ref,on=keys,validate='one_to_one');assert len(joined)==90
assert (joined.n_shared==joined.n).all()
for i in range(5):joined[f'diff_H{i}']=abs(joined[f'PP.H{i}']-joined[f'PP.H{i}.abf'])
joined.to_csv(OUT/'comparison.csv',index=False)
result={'software_version':'0.1.12','reference':'Full installed R coloc 5.2.3 coloc.abf','settings':90,'posterior_vectors_compared':90,'components_per_vector':5,'max_posterior_absolute_difference':float(joined.filter(like='diff_H').to_numpy().max()),'effect_prior_method':'Equivalent unit rescaling of beta and SE together: .15/sd_prior1 for quant(sdY=1), .20/sd_prior2 for cc; z scores unchanged. No upstream package function modified.','includes_six_default_effect_prior_cases':True,'independent_biological_replicates':False,'tolerance':1e-10}
result['all_passed']=result['max_posterior_absolute_difference']<result['tolerance']
result['input_grid_sha256']=hashlib.sha256((Path(__file__).parent/'qa/molecular/prior_grid.csv').read_bytes()).hexdigest()
result['reference_script_sha256']=hashlib.sha256(Path(__file__).with_suffix('.R').read_bytes()).hexdigest()
(OUT/'summary.json').write_text(json.dumps(result,indent=2),encoding='utf8');print(json.dumps(result,indent=2));assert result['all_passed']
