"""Fresh prespecified simulation replay, with transparent Python fallback arms."""
from pathlib import Path
import sys,json,time,hashlib,importlib.util,concurrent.futures,os
import numpy as np,pandas as pd
from scipy.stats import binomtest
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT/'src'))
spec=importlib.util.spec_from_file_location('design',ROOT/'benchmark/scripts/run_simulations.py');design=importlib.util.module_from_spec(spec);spec.loader.exec_module(design)
from mr_analysis_mcp.engine.mr_methods import ivw_fixed_effect,ivw_multiplicative_random_effects,mr_egger,weighted_median,MRInput
from mr_analysis_mcp.engine.mr_raps import _python_raps
OUT=Path(__file__).parent/'qa/simulations';OUT.mkdir(parents=True,exist_ok=True)
SEED=20261123;REPS=1000;BOOT=1000
def scenario(name):
 cfg=design.SCENARIOS[name];alpha,sx,sy,pleio,rho,mode=design._scenario_design(name,cfg)
 rows=[];errors=[];filtered=[];start=time.monotonic()
 for rep in range(REPS):
  data=design._simulate_replicate(cfg['beta_true'],alpha,sx,sy,pleio,rho,mode,np.random.default_rng(SEED+rep))
  funcs={'ivw_fixed':ivw_fixed_effect,'ivw_mre':ivw_multiplicative_random_effects,'egger_t':mr_egger,
   'weighted_median':lambda x:weighted_median(x,n_bootstrap=BOOT,seed=SEED+rep),
   'raps_python_fallback':lambda x:_python_raps(x,over_dispersion=True,loss='huber')}
  for method,fun in funcs.items():
   try:
    z=fun(data)
    if not all(np.isfinite([z.beta,z.se,z.pval])):raise ValueError('nonfinite result')
    rows.append(dict(scenario=name,replicate=rep,method=method,beta_true=cfg['beta_true'],beta=z.beta,se=z.se,pval=z.pval,lower=z.ci_lower,upper=z.ci_upper,n_snps=len(alpha)))
   except Exception as e:errors.append(dict(scenario=name,replicate=rep,method=method,error=str(e)))
  if name=='weak_iv':
   mask=(data.beta_exposure/data.se_exposure)**2>=10
   n=int(mask.sum());record=dict(scenario='weak_iv_F_ge_10',replicate=rep,retained=n)
   if n<2:record.update(status='insufficient_instruments')
   else:
    sub=MRInput(data.beta_exposure[mask],data.se_exposure[mask],data.beta_outcome[mask],data.se_outcome[mask],[s for s,m in zip(data.snp_ids,mask) if m])
    for method,fun in [('ivw_fixed',ivw_fixed_effect),('ivw_mre',ivw_multiplicative_random_effects),('weighted_median',funcs['weighted_median'])]:
     try:
      z=fun(sub);rows.append(dict(scenario='weak_iv_F_ge_10',replicate=rep,method=method,beta_true=cfg['beta_true'],beta=z.beta,se=z.se,pval=z.pval,lower=z.ci_lower,upper=z.ci_upper,n_snps=n))
     except Exception as e:errors.append(dict(scenario='weak_iv_F_ge_10',replicate=rep,method=method,error=str(e)))
    record.update(status='attempted')
   filtered.append(record)
 df=pd.DataFrame(rows);df.to_csv(OUT/f'{name}_replicates.csv',index=False)
 (OUT/f'{name}_errors.json').write_text(json.dumps(errors,indent=2),encoding='utf-8')
 if filtered:pd.DataFrame(filtered).to_csv(OUT/'weak_iv_filter_ledger.csv',index=False)
 return dict(scenario=name,rows=len(rows),fit_errors=len(errors),elapsed_seconds=time.monotonic()-start)
def main():
 with concurrent.futures.ProcessPoolExecutor(max_workers=4) as pool:
  futures={pool.submit(scenario,n):n for n in design.SCENARIOS}
  done=[]
  for f in concurrent.futures.as_completed(futures):
   z=f.result();done.append(z);print(json.dumps(z),flush=True)
 raw=pd.concat([pd.read_csv(OUT/f'{n}_replicates.csv') for n in design.SCENARIOS],ignore_index=True);raw.to_csv(OUT/'all_replicates.csv',index=False)
 rows=[]
 for (name,method),g in raw.groupby(['scenario','method']):
  true=float(g.beta_true.iloc[0]);n=len(g);k=int((g.pval<.05).sum());ci=binomtest(k,n).proportion_ci()
  rows.append(dict(scenario=name,method=method,attempted_replicates=REPS,valid_replicates=n,bias=float(g.beta.mean()-true),rmse=float(np.sqrt(np.mean((g.beta-true)**2))),coverage=float(((g.lower<=true)&(g.upper>=true)).mean()),rejection_rate=k/n,rejection_ci_low=ci.low,rejection_ci_high=ci.high,median_n=float(g.n_snps.median())))
 pd.DataFrame(rows).to_csv(OUT/'summary.csv',index=False)
 summary=dict(seed=SEED,design_seed=999999,replicates_per_scenario=REPS,bootstrap_draws=BOOT,scenarios=done,
  backends={'ivw_fixed':'Python core','ivw_mre':'Python core','egger_t':'Python core','weighted_median':'corrected core','raps_python_fallback':'explicit _python_raps; not R mr.raps'},
  source_sha256=hashlib.sha256((ROOT/'src/mr_analysis_mcp/engine/mr_methods.py').read_bytes()).hexdigest(),
  limits=['Seven inherited generative settings with stable SHA-256 scenario design seeds; not participant-overlap fractions','The F-filter arm is a selection sensitivity and retains insufficient-instrument replicates in its ledger','Python RAPS fallback is not represented as the R reference implementation','No claim that MCP alters statistical identification; no pooled general FDR assertion'])
 (OUT/'run_manifest.json').write_text(json.dumps(summary,indent=2),encoding='utf-8');print('COMPLETED',len(raw),'valid estimates',flush=True)
if __name__=='__main__':main()
