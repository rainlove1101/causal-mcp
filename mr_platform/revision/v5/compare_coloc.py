from pathlib import Path
import os,sys,json,subprocess
import pandas as pd,numpy as np
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT/'src'))
from mr_analysis_mcp.data.harmonise import harmonise_alleles
from mr_analysis_mcp.engine.coloc import coloc_abf
PRIVATE=ROOT.parent/'mr_platform/results/sourcev5_v0112_validation_20261128';PRIVATE.mkdir(exist_ok=True)
OUT=Path(__file__).parent/'qa/r_coloc';OUT.mkdir(parents=True,exist_ok=True)
py=[]
for gene in ['PCSK9','IL6R']:
 folder=PRIVATE/gene
 x=pd.read_csv(folder/f'{gene}.csv');y=pd.read_csv(folder/'outcome.csv');harm=harmonise_alleles(x,y)
 d=pd.DataFrame(harm['harmonised_snps']);d=d[~d['ambiguous']].copy() if 'ambiguous' in d else d
 d.to_csv(PRIVATE/f'{gene}_harmonised_dense.csv',index=False)
 for p12 in [1e-6,1e-5,1e-4]:
  z=coloc_abf(d.beta_exp.to_numpy(),d.se_exp.to_numpy(),d.beta_out.to_numpy(),d.se_out.to_numpy(),p1=1e-4,p2=1e-4,p12=p12,sd_prior1=.15,sd_prior2=.2).to_dict()
  py.append(dict(gene=gene,p12=p12,**{f'py_H{i}':z[f'PP.H{i}'] for i in range(5)}))
p=subprocess.run(['Rscript',str(Path(__file__).with_suffix('.R')),str(ROOT),str(PRIVATE)],capture_output=True,text=True)
(OUT/'run.log').write_text(p.stdout+p.stderr,encoding='utf-8');p.check_returncode()
r=pd.read_csv(OUT/'r_posteriors.csv');comparison=r.merge(pd.DataFrame(py),on=['gene','p12'])
for i in range(5):comparison[f'diff_H{i}']=abs(comparison[f'PP.H{i}.abf']-comparison[f'py_H{i}'])
comparison.to_csv(OUT/'comparison.csv',index=False)
summary=dict(reference='R coloc 5.2.3 coloc.abf, full installed package',cases=len(comparison),genes=['PCSK9','IL6R'],p12=[1e-6,1e-5,1e-4],p1=1e-4,p2=1e-4,
 quantitative_sdY=1,effect_prior_sd=[.15,.2],max_posterior_absolute_difference=float(comparison.filter(like='diff_').to_numpy().max()),
 limits='Same dense harmonized inputs; quantitative sdY=1 and fixed supplied effect priors; this verifies computations, not biological causality or multi-signal adequacy')
summary['all_passed']=summary['max_posterior_absolute_difference']<1e-10
(OUT/'summary.json').write_text(json.dumps(summary,indent=2),encoding='utf-8');print(json.dumps(summary,indent=2));assert summary['all_passed']
