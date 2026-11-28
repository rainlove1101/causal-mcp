"""Held-out computed fixtures and an unscored bundle for independent experts."""
from pathlib import Path
import sys,json,numpy as np
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT/'src'))
from mr_analysis_mcp.engine.mr_methods import MRInput,run_mr_analysis
from mr_analysis_mcp.engine.reporting import render_report
from mr_analysis_mcp.engine.grounding import interpret
OUT=Path(__file__).parent/'qa/reporting';OUT.mkdir(parents=True,exist_ok=True)
rng=np.random.default_rng(20261124);records=[];checks=[]
def safe(value):
 if isinstance(value,dict):return {k:safe(v) for k,v in value.items()}
 if isinstance(value,(list,tuple)):return [safe(v) for v in value]
 if isinstance(value,np.generic):value=value.item()
 if isinstance(value,float) and not np.isfinite(value):return None
 return value
for i in range(128):
 n=[1,2,4,20][i%4];theta=[-.4,0,.4][i%3];bx=rng.uniform(.08,.2,n);sx=np.full(n,.01);sy=np.full(n,.025)
 by=theta*bx+rng.normal(0,sy,n)+(rng.normal(0,.05,n) if i%5==0 else 0)
 mr=run_mr_analysis(MRInput(bx,sx,by,sy,[f'fixture_{i}_{j}' for j in range(n)]),methods=['ivw','mr_egger','weighted_median'],n_bootstrap=1000,seed=20261124+i)
 p=mr.primary_result
 result=dict(primary_method=p.method,primary_beta=p.beta,primary_se=p.se,primary_pval=p.pval,primary_ci=[p.ci_lower,p.ci_upper],
   results=[dict(method=z.method,beta=z.beta,se=z.se,pval=z.pval,ci_lower=z.ci_lower,ci_upper=z.ci_upper) for z in mr.results],diagnostics=mr.diagnostics,heterogeneity=mr.heterogeneity,pleiotropy=mr.pleiotropy)
 result=safe(result) # Match the server's strict JSON null representation.
 result['analysis_evidence']={'context':{'data_provenance':{'fixture':{'provenance':{'data_mode':'synthetic-demo','source_url':'urn:causal-mcp:computed-reporting-fixture'}}}}}
 obj=interpret(result);claims={x['claim_id']:x for x in obj['claims']}
 en,ei=render_report({},str(i),result,language='en');zh,zi=render_report({},str(i),result,language='zh')
 estimates={z.method:float(z.beta) for z in mr.results if np.isfinite(z.beta)}
 agreement=None if len(estimates)<2 else (all(b>0 for b in estimates.values()) or all(b<0 for b in estimates.values()))
 one=dict(case=i,primary_numbers=claims['primary_effect']['evidence_fields']['primary_beta']==p.beta and claims['primary_effect']['evidence_fields']['primary_pval']==p.pval,
  significance_wording=('No statistically significant' in claims['primary_effect']['claim_text'])==(p.pval>=.05),
  method_agreement=claims['method_consistency']['evidence_fields']['direction_consistent']==agreement,
  report_interpretation_parity=ei['claims']==zi['claims']==obj['claims'],
  no_unprovided_coloc='colocalisation' not in claims,
  unavailable_egger=(('pleiotropy_unavailable' in claims) if n<3 else True),
  unavailable_heterogeneity=(('heterogeneity_unavailable' in claims) if n<2 else True))
 assert all(v for k,v in one.items() if k!='case'),one
 checks.append(one);records.append(dict(blinded_case_id=f'B{i:03d}',result=result,english=en,chinese=zh))
(OUT/'expert_bundle.jsonl').write_text('\n'.join(json.dumps(r,ensure_ascii=False,allow_nan=False) for r in records)+'\n',encoding='utf-8')
(OUT/'invariant_checks.json').write_text(json.dumps(checks,indent=2),encoding='utf-8')
summary=dict(cases=128,invariants_per_case=7,all_passed=True,seed=20261124,
 kind='New independent random-stream, internally generated computed fixtures; automatic software checks only',
 expert_ratings='Not performed; bundle prepared without fabricated scores',
 limits='No independent biological sampling, human judgment, comparative reporting superiority or full STROBE-MR certification')
(OUT/'summary.json').write_text(json.dumps(summary,indent=2),encoding='utf-8');print(json.dumps(summary,indent=2))
