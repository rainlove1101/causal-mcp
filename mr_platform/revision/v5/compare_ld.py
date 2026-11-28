from pathlib import Path
import subprocess,json,numpy as np,pandas as pd
from mr_analysis_mcp.data.local_ld import LocalLDClumper

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT.parent/'mr_platform/results/sourcev5_v0112_validation_20261128/ld'
subprocess.run(['Rscript',str(Path(__file__).with_suffix('.R')),str(OUT)],check=True)
results=[]
for gene in ['PCSK9','IL6R']:
 z=np.load(OUT/f'{gene}_ld.npz',allow_pickle=False)
 r=pd.read_csv(OUT/f'{gene}_r_r2.csv').to_numpy()
 error=float(np.max(abs(z['r2']-r)));assert error<1e-12
 d=pd.read_csv(OUT.parent/gene/f'{gene}.csv')
 d=d[~d.rsid.duplicated(keep=False)].copy();d['pos']=d['pos'] if 'pos' in d else d['position'];d.attrs['genome_build']='GRCh37'
 d=d[d['pval' if 'pval' in d else 'p']<5e-8]
 c=LocalLDClumper(OUT/f'{gene}_ld.npz',d,'EUR',10000,.001)
 ids=c(d.rsid.tolist(),d['pval' if 'pval' in d else 'p'].tolist())
 results.append(dict(gene=gene,matrix_dimension=len(r),max_absolute_r2_difference=error,retained_ids=ids,**c.diagnostics))
target=Path(__file__).parent/'qa/local_ld/r_comparison.json';target.write_text(json.dumps(results,indent=2))
print(json.dumps([{k:v for k,v in a.items() if k not in ['reference_metadata','reference_unavailable_ids']} for a in results],indent=2))
