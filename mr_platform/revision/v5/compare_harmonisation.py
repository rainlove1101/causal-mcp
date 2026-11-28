from pathlib import Path
import sys,json,subprocess,hashlib,urllib.request
import pandas as pd,numpy as np
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT/'src'))
from mr_analysis_mcp.data.harmonise import harmonise_alleles
OUT=Path(__file__).parent/'qa/harmonisation_reference';OUT.mkdir(exist_ok=True)
source_file=OUT/'harmonise.R'
if not source_file.exists():
 with urllib.request.urlopen('https://raw.githubusercontent.com/MRCIEU/TwoSampleMR/c08ab8a67b457d8ab87dcb7f6d33d8c8452e4cc6/R/harmonise.R',timeout=30) as response:
  source_file.write_bytes(response.read())
assert hashlib.sha256(source_file.read_text(encoding='utf-8').encode()).hexdigest()=='e41802426409783709e64a41ce853aa7432c066ea5dc7753bb1699d5e73dfb17','Upstream source changed; review before refreshing the reference hash'
rows=[]
for label,A,B,fa,fb in [('forward','AG','AG',.1,.1),('reverse','AG','GA',.1,.9),('strand','AG','TC',.1,.1),('strand_reverse','AG','CT',.1,.9),
 ('pal_same','AT','AT',.1,.1),('pal_opposite_freq','AT','AT',.1,.9),('pal_reverse','AT','TA',.1,.9),('pal_reverse_extra','AT','TA',.1,.1),
 ('pal_missing','AT','AT',.1,np.nan),('pal_middle','AT','AT',.1,.5),('incompatible_pal','AT','CG',.1,.1),('incompatible_nonpal','AG','AC',.1,.1)]:
 rows.append(dict(rsid=label,A1=A[0],A2=A[1],B1=B[0],B2=B[1],fA=fa,fB=fb,betaA=.2,betaB=.1))
d=pd.DataFrame(rows);d.to_csv(OUT/'cases.csv',index=False)
script="""args<-commandArgs(trailingOnly=TRUE)
source(file.path(args[1],'harmonise.R'))
d<-read.csv(file.path(args[1],'cases.csv'))
r<-with(d,harmonise_22(rsid,A1,A2,B1,B2,betaA,betaB,fA,fB,0.08,2))
r$kept<-!r$remove & !r$ambiguous
write.csv(r,file.path(args[1],'R_cases.csv'),row.names=FALSE)
"""
(OUT/'run.R').write_text(script,encoding='utf-8')
p=subprocess.run(['Rscript',str(OUT/'run.R'),str(OUT)],capture_output=True,text=True);(OUT/'run.log').write_text(p.stdout+p.stderr,encoding='utf-8');p.check_returncode()
x=pd.DataFrame(dict(rsid=d.rsid,ea=d.A1,oa=d.A2,eaf=d.fA,beta=d.betaA,se=.01,pval=1e-10))
y=pd.DataFrame(dict(rsid=d.rsid,ea=d.B1,oa=d.B2,eaf=d.fB,beta=d.betaB,se=.02,pval=1e-5))
res=harmonise_alleles(x,y);kept={r['rsid']:r for r in res['harmonised_snps']};r=pd.read_csv(OUT/'R_cases.csv');comparisons=[]
for row in r.to_dict('records'):
 name=row['SNP'];actual=name in kept
 # Ambiguous records are retained only as excluded diagnostics by the engine.
 if actual and kept[name].get('ambiguous',False):actual=False
 beta=(kept[name].get('beta_out',kept[name].get('beta_outcome')) if actual else None)
 comparisons.append(dict(case=name,kept_R=bool(row['kept']),kept_python=actual,beta_R=row['beta.outcome'] if row['kept'] else None,beta_python=beta,
   passes=bool(row['kept'])==actual and (not actual or abs(beta-row['beta.outcome'])<1e-12)))
pd.DataFrame(comparisons).to_csv(OUT/'comparison.csv',index=False)
s=dict(reference_url='https://raw.githubusercontent.com/MRCIEU/TwoSampleMR/c08ab8a67b457d8ab87dcb7f6d33d8c8452e4cc6/R/harmonise.R',reference_sha256=hashlib.sha256((OUT/'harmonise.R').read_bytes()).hexdigest(),
 reference_scope='Official source function harmonise_22 run under base R, tolerance=.08, action=2; full installed TwoSampleMR package not used',
 cases=len(comparisons),all_passed=all(z['passes'] for z in comparisons))
(OUT/'summary.json').write_text(json.dumps(s,indent=2),encoding='utf-8');print(json.dumps(s,indent=2));assert s['all_passed']
