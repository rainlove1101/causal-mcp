from pathlib import Path
import json,sys,subprocess,hashlib
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[2];OUT=Path(__file__).parent/'qa/r_reference';OUT.mkdir(parents=True,exist_ok=True)
sys.path.insert(0,str(ROOT/'src'))
from mr_analysis_mcp.engine.mr_methods import MRInput,ivw_fixed_effect,ivw_multiplicative_random_effects,mr_egger,weighted_median,_weighted_quantile_median
inputs=ROOT/'benchmark/results/frozen_inputs'
p=subprocess.run(['Rscript',str(Path(__file__).with_name('rerun_reference.R')),str(inputs),str(OUT)],capture_output=True,text=True)
(OUT/'run.log').write_text(p.stdout+p.stderr,encoding='utf-8');p.check_returncode()
ref=pd.read_csv(OUT/'r_results.csv');rows=[]
for pair,g in ref.groupby('pair'):
 d=pd.read_csv(inputs/f'{pair}.csv');x=MRInput(d.beta_exp.to_numpy(),d.se_exp.to_numpy(),d.beta_out.to_numpy(),d.se_out.to_numpy(),d.rsid.tolist())
 for method,z in [('ivw_fixed',ivw_fixed_effect(x)),('ivw_random',ivw_multiplicative_random_effects(x)),('egger_t',mr_egger(x)),('weighted_median',weighted_median(x,n_bootstrap=10000,seed=20261123))]:
  r=g[g.method==method].iloc[0]
  rows.append(dict(pair=pair,method=method,beta_python=z.beta,beta_R=r.beta,se_python=z.se,se_R=r.se,p_python=z.pval,p_R=r.pval,
    lower_python=z.ci_lower,upper_python=z.ci_upper,lower_R=r.lower,upper_R=r.upper,
    abs_native_ci_diff=max(abs(z.ci_lower-r.lower),abs(z.ci_upper-r.upper)),
    abs_beta_diff=abs(z.beta-r.beta),abs_se_diff=abs(z.se-r.se),abs_p_diff=abs(z.pval-r.pval),se_ratio=z.se/r.se,input_sha256=hashlib.sha256((inputs/f'{pair}.csv').read_bytes()).hexdigest()))
table=pd.DataFrame(rows);table.to_csv(OUT/'comparison.csv',index=False)
d=pd.read_csv(sorted(inputs.glob('*.csv'))[0]);w=(d.beta_exp/d.se_out).to_numpy()**2
bx=pd.read_csv(OUT/'common_bx.csv').to_numpy();by=pd.read_csv(OUT/'common_by.csv').to_numpy()
v=np.array([_weighted_quantile_median(y/x,w) for x,y in zip(bx,by)])
r=pd.read_csv(OUT/'common_bootstrap.csv').beta.to_numpy()
wm=table[table.method=='weighted_median'];exact=table[table.method!='weighted_median']
summary=dict(kind='Frozen-input estimator validation; not biological replication',pairs=int(len(wm)),comparisons=len(table),bootstrap_iterations=10000,
 max_exact_beta_diff=float(exact.abs_beta_diff.max()),max_exact_se_diff=float(exact.abs_se_diff.max()),max_exact_p_diff=float(exact.abs_p_diff.max()),
 max_exact_native_ci_diff=float(exact.abs_native_ci_diff.max()),
 weighted_median_max_beta_diff=float(wm.abs_beta_diff.max()),weighted_median_independent_rng_se_ratio_range=[float(wm.se_ratio.min()),float(wm.se_ratio.max())],
 common_draws=2000,common_draw_max_beta_diff=float(np.max(abs(v-r))),common_draw_se_diff=float(abs(np.std(v,ddof=1)-np.std(r,ddof=1))),
 equal_weight_counterexample=float(_weighted_quantile_median(np.array([-1.,0,1]),np.ones(3))),
 rng_note='R Mersenne-Twister and NumPy default_rng streams differ; independent bootstrap SEs are not expected to match bitwise.')
(OUT/'summary.json').write_text(json.dumps(summary,indent=2),encoding='utf-8');print(json.dumps(summary,indent=2))
assert summary['max_exact_beta_diff']<1e-10 and summary['max_exact_se_diff']<1e-10 and summary['max_exact_p_diff']<1e-10
assert summary['weighted_median_max_beta_diff']<1e-10 and summary['common_draw_max_beta_diff']<1e-10 and summary['common_draw_se_diff']<1e-10
edges=[]
for _,r in pd.read_csv(OUT/'egger_edge_results.csv').iterrows():
 bx=np.array([.1,.2,.3,.4]);by=.3*bx+r.scale*np.array([1,-1,-1,1])
 z=mr_egger(MRInput(bx,np.full(4,.01),by,np.full(4,.05),list('abcd')))
 diff=max(abs(z.beta-r.beta),abs(z.se-r.se),abs(z.pval-r.pval),abs(z.ci_lower-r.lower),abs(z.ci_upper-r.upper))
 edges.append(dict(scale=r.scale,max_absolute_difference=diff));assert diff<1e-10
(OUT/'egger_edge_comparison.json').write_text(json.dumps(edges,indent=2),encoding='utf-8')
assert summary['max_exact_native_ci_diff']<1e-10
