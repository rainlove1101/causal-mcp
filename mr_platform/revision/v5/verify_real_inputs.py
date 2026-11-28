from pathlib import Path
import sys,json,hashlib,tarfile,gzip,time,concurrent.futures
import pandas as pd,numpy as np
ROOT=Path(__file__).resolve().parents[2];BASE=ROOT.parent/'mr_platform/data/external_pqtl';OUT=Path(__file__).parent/'qa/input_identity';OUT.mkdir(parents=True,exist_ok=True)
SPECS={'PCSK9':('PCSK9_Q8NBP7_OID20235_v1_Cardiometabolic.tar',54500000,56500000),'IL6R':('IL6R_P08887_OID20385_v1_Cardiometabolic.tar',153400000,155500000)}
def check(gene):
 name,start,end=SPECS[gene];path=BASE/'ukb_ppp'/name;d=pd.read_csv(BASE/'processed'/f'{gene.lower()}_ukbppp_cis_pqtl.csv')
 lookup={};header=None;t0=time.monotonic()
 with tarfile.open(path) as tf:
  member=next(m for m in tf.getmembers() if 'discovery_chr1_' in m.name)
  with gzip.GzipFile(fileobj=tf.extractfile(member)) as gz:
   header=gz.readline().decode().split();idx={s:i for i,s in enumerate(header)}
   for line in gz:
    v=line.decode().split();vid=v[idx['ID']];fields=vid.split(':')
    if len(fields)<4:continue
    pos=int(fields[1])
    if not start<=pos<=end:continue
    lookup[vid]=dict(chr=int(fields[0]),pos=pos,ea=fields[3].upper(),oa=fields[2].upper(),eaf=float(v[idx['A1FREQ']]),beta=float(v[idx['BETA']]),se=float(v[idx['SE']]),log10p=float(v[idx['LOG10P']]),n=int(float(v[idx['N']])))
 missing=[];mismatches=[]
 for row in d.to_dict('records'):
  vid=row['variant_id'];r=lookup.get(vid)
  if r is None:missing.append(vid);continue
  bad=[k for k in ['chr','pos','ea','oa','n'] if str(row[k])!=str(r[k])]
  bad += [k for k in ['eaf','beta','se','log10p'] if not np.isclose(row[k],r[k],rtol=1e-12,atol=1e-14)]
  if bad:mismatches.append(dict(variant_id=vid,fields=bad))
 return dict(gene=gene,processed_rows=len(d),raw_region_rows=len(lookup),missing_count=len(missing),mismatch_count=len(mismatches),missing_ids=missing[:10],mismatch_examples=mismatches[:10],raw_member=member.name,raw_header=header,
  all_processed_associations_match_raw=not missing and not mismatches,elapsed_seconds=time.monotonic()-t0,
  limits='Verifies local processed rows against the local archive, not an authenticated registry checksum or every upstream phenotype assumption')
if __name__=='__main__':
 results=list(concurrent.futures.ThreadPoolExecutor(2).map(check,SPECS))
 (OUT/'raw_to_processed.json').write_text(json.dumps(results,indent=2),encoding='utf-8');print(json.dumps(results,indent=2));assert all(r['all_processed_associations_match_raw'] for r in results)
