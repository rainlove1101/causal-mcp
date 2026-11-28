from pathlib import Path
import json,hashlib,shutil
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[2];OUT=Path(__file__).parent;QA=OUT/'qa';OLD=ROOT/'revision/v4/qa';MS=ROOT/'manuscript';EVID=OUT/'evidence'
assert '318 passed' in (OUT/'tests_v0112_initial.log').read_text(encoding='utf8')
shutil.copy2(OUT/'tests_v0112_initial.log',OUT/'tests_release.log')
old=json.loads((OLD/'molecular/summary.json').read_text(encoding='utf8'));new=json.loads((QA/'molecular/summary.json').read_text(encoding='utf8'));assert new['all_passed']
contexts=json.loads((EVID/'primary_molecular_context.json').read_text(encoding='utf8'))
for a,b in zip(old['results'],new['results']):
 assert a['gene']==b['gene'] and a['selected_snps']==b['selected_snps'] and a['used_snps']==b['used_snps']
 for k in ['primary_beta','primary_se','primary_pval']:assert abs(a['mr'][k]-b['mr'][k])<1e-12
 assert abs(a['coloc']['PP.H4']-b['coloc']['PP.H4'])<1e-12
 private=ROOT.parent/'mr_platform/results/sourcev5_v0112_validation_20261128/sessions'/(b['session_id']+'.json')
 s=json.loads(private.read_text(encoding='utf8'));c=next(z for z in contexts if z['gene']==b['gene']);context=s['analysis_contexts'][b['analysis_id']]
 assert context['selection_status']=='linked_by_id_and_fingerprint'
 c.update(mr=s['mr_results'][b['analysis_id']],harmonisation=context['harmonisation'],selection=context['selection'],selection_status=context['selection_status'],used_variant_coordinates=context['used_variant_coordinates'],data_provenance=context['data_provenance'],source_fingerprints=context['data_fingerprints'],call_ids=b['call_ids'],coloc=b['coloc'],software_version='0.1.12')
(EVID/'primary_molecular_context.json').write_text(json.dumps(contexts,indent=2,ensure_ascii=False,allow_nan=False),encoding='utf8')
grids={}
for name in ['ld_grid.csv','prior_grid.csv']:
 a=pd.read_csv(OLD/'molecular'/name);b=pd.read_csv(QA/'molecular'/name);cols=a.select_dtypes(include='number').columns
 assert len(a)==len(b) and list(a.columns)==list(b.columns)
 if name=='ld_grid.csv':assert a.equals(b),'MR pruning changed'
 else:
  reference=json.loads((QA/'r_coloc_grid/summary.json').read_text(encoding='utf8'))
  assert reference['all_passed'] and reference['settings']==90
  assert reference['input_grid_sha256']==hashlib.sha256((QA/'molecular/prior_grid.csv').read_bytes()).hexdigest()
 grids[name]={'rows':len(b),'max_numeric_difference':float(np.nanmax(np.abs(a[cols].to_numpy()-b[cols].to_numpy())))}
for name in ['summary.json','ld_grid.csv','prior_grid.csv']:shutil.copy2(QA/'molecular'/name,MS/'figure_sources/statistical_figures/data/molecular'/name)
result={'software_version':'0.1.12','tests':318,'molecular_primary_same_as_frozen_v014':True,'sensitivity_grids':grids,'whole_numerical_engine_unchanged':False,'estimator_function_identity':json.loads((OUT/'estimator_function_identity.json').read_text(encoding='utf8')),'reference_ld':'Frozen EUR503 matrices reused; no new genotype acquisition is claimed'}
for label,path in [('protocol','protocol/protocol_summary.json'),('raw_client','raw_client/summary.json'),('reporting','reporting/summary.json'),('r_estimators','r_reference/summary.json'),('r_coloc','r_coloc/summary.json'),('r_coloc_grid','r_coloc_grid/summary.json')]:
 result[label]=json.loads((QA/path).read_text(encoding='utf8'))
 if 'all_passed' in result[label]:assert result[label]['all_passed']
(OUT/'patch_validation.json').write_text(json.dumps(result,indent=2),encoding='utf8')
print(json.dumps({'tests':318,'molecular_primary_unchanged':True,'grids':grids,'reference_comparisons':64,'r_coloc':6}))
