"""Fresh, clearly separate corrected-engine molecular sensitivity grids."""
from pathlib import Path
import sys,json,itertools
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT/'src'))
from mr_analysis_mcp.data.local_ld import LocalLDClumper
from mr_analysis_mcp.data.harmonise import harmonise_alleles,extract_harmonised_arrays
from mr_analysis_mcp.engine.iv_selection import select_instruments
from mr_analysis_mcp.engine.mr_methods import MRInput,run_mr_analysis
from mr_analysis_mcp.engine.coloc import coloc_abf
PRIVATE=ROOT.parent/'mr_platform/results/sourcev5_v0112_validation_20261128'
OUT=Path(__file__).parent/'qa/molecular';OUT.mkdir(exist_ok=True)
priors=[];fits=[]
for gene in ['PCSK9','IL6R']:
 x=pd.read_csv(PRIVATE/gene/f'{gene}.csv');y=pd.read_csv(PRIVATE/gene/'outcome.csv');x.attrs['genome_build']='GRCh37'
 dense=extract_harmonised_arrays(harmonise_alleles(x,y))
 for p12,sd1,sd2 in itertools.product([1e-6,5e-6,1e-5,5e-5,1e-4],[.1,.15,.2],[.15,.2,.25]):
  z=coloc_abf(dense['beta_exposure'],dense['se_exposure'],dense['beta_outcome'],dense['se_outcome'],p1=1e-4,p2=1e-4,p12=p12,sd_prior1=sd1,sd_prior2=sd2).to_dict()
  priors.append(dict(gene=gene,p1=1e-4,p2=1e-4,p12=p12,sd_prior1=sd1,sd_prior2=sd2,n_shared=len(dense['snp_ids']),**{k:v for k,v in z.items() if k.startswith('PP.H')}))
 for r2,kb in itertools.product([.001,.01,.05],[500,10000]):
  clumper=LocalLDClumper(PRIVATE/'ld'/f'{gene}_ld.npz',x,'EUR',kb,r2)
  s=select_instruments(x,clumper=clumper,clumping='local_reference',ld_clump_kb=kb,ld_r2_threshold=r2,steiger_filter=False)
  ids=[z['rsid'] for z in s['instruments']]
  a=extract_harmonised_arrays(harmonise_alleles(x[x.rsid.isin(ids)],y))
  mr=run_mr_analysis(MRInput(**{k:a[k] for k in ['beta_exposure','se_exposure','beta_outcome','se_outcome','snp_ids']}),methods=['ivw','weighted_median'],n_bootstrap=2000,seed=20261123,outcome_is_binary=True)
  p=mr.primary_result
  fits.append(dict(gene=gene,r2=r2,kb=kb,selected_n=len(ids),used_n=len(a['snp_ids']),method=p.method,beta=p.beta,se=p.se,pval=p.pval,selected_ids=ids,used_ids=a['snp_ids']))
pd.DataFrame(priors).to_csv(OUT/'prior_grid.csv',index=False)
pd.DataFrame(fits).to_csv(OUT/'ld_grid.csv',index=False)
print(pd.DataFrame(priors).groupby('gene')['PP.H4'].agg(['min','max']).to_string())
print(pd.DataFrame(fits).drop(columns=['selected_ids','used_ids']).to_string(index=False))
