"""Genuine GEO-derived associations; retain null selection outcomes."""
from pathlib import Path
import json,sys,os,asyncio,hashlib,zlib
import pandas as pd,numpy as np
from mcp import ClientSession,StdioServerParameters
from mcp.client.stdio import stdio_client
ROOT=Path(__file__).resolve().parents[2]
RAW=Path(__file__).parent/'qa/extension_sources'
OUT=ROOT.parent/'mr_platform/results/sourcev5_validation_20261127/geo';OUT.mkdir(parents=True,exist_ok=True)
QA=Path(__file__).parent/'qa/geo';QA.mkdir(exist_ok=True)
members=json.loads((RAW/'jax_zip_members.json').read_text());manifest=[]
for gene,ensg,chunk in [('IL6R','ENSG00000160712',33),('ADAR','ENSG00000160710',34)]:
 p=RAW/f'cd4_nc_chr1_chunk_{chunk}.parquet';b=p.read_bytes()
 member=next(x for x in members if x['name']==f'zenodo_allsumstats/CD4_NC/chr1/chunk_{chunk}.nb.cis_qtl_pairs.1.wald.parquet')
 assert zlib.crc32(b)==member['crc32']
 raw=pd.read_parquet(p);d=raw[raw.phenotype_id==ensg].copy();n=len(d)
 d=d[d.converged&np.isfinite(d.slope)&np.isfinite(d.slope_se)&(d.slope_se>0)&d.pval_nominal.between(0,1)&d.af.between(0,1)&d.a0.isin(list('ACGT'))&d.a1.isin(list('ACGT'))&(d.a0!=d.a1)]
 # Frozen Zenodo README, not the later live library convention: a0 is ALT/effect.
 d=d.rename(columns={'chrom':'chr','a0':'ea','a1':'oa','af':'eaf','slope':'beta','slope_se':'se','pval_nominal':'pval'})
 d['rsid']=d.chr.astype(str)+':'+d.pos.astype(str)
 d=d[~d.rsid.duplicated(keep=False)].copy()
 target=OUT/f'{gene}_CD4_NC.csv';d[['rsid','chr','pos','ea','oa','eaf','beta','se','pval']].to_csv(target,index=False)
 manifest.append(dict(gene=gene,feature=ensg,cell_type='CD4_NC',raw_gene_rows=n,usable_rows=len(d),min_p=float(d.pval.min()),significant_count=int((d.pval<5e-8).sum()),
  member_name=member['name'],member_crc32=member['crc32'],member_sha256=hashlib.sha256(b).hexdigest(),prepared_sha256=hashlib.sha256(target.read_bytes()).hexdigest(),path=str(target)))

async def main():
 transcript=[];checks={}
 env=dict(os.environ,PYTHONPATH=str(ROOT/'src'),CAUSAL_MCP_ALLOW_SERVER_TOKEN='0',PYTHONUTF8='1',SESSION_DIR=str(OUT/'sessions'),CAUSAL_MCP_AUDIT_DIR=str(OUT/'audit'))
 async with stdio_client(StdioServerParameters(command=sys.executable,args=['-m','mr_analysis_mcp.server'],env=env)) as (r,w):
  async with ClientSession(r,w) as client:
   await client.initialize()
   async def call(name,args,error=False):
    res=await client.call_tool(name,args);data=json.loads(res.content[0].text)
    transcript.append(dict(tool=name,arguments=args,isError=res.isError,result=data));assert bool(res.isError)==error,data
    return data
   for x in manifest:
    sid=(await call('create_session',{'study_title':f'GEO-derived {x["gene"]} CD4_NC input and no-instrument test'}))['session_id'];base={'session_id':sid};did=x['gene']+'_CD4_NC'
    imp=await call('import_summary_statistics',dict(base,path=x['path'],dataset_id=did,accession='GSE196830; Zenodo 14968281 v2',source_url='https://zenodo.org/records/14968281',genome_build='GRCh37',effect_scale='log_rate'))
    sel=await call('select_instruments',dict(base,exposure_gwas_id=did,p_threshold=5e-8,f_stat_threshold=10,clumping='distance',steiger_filter=False))
    assert sel['n_instruments']==0
    await call('run_mr',dict(base,exposure_gwas_id=did,outcome_gwas_id='not_loaded',instrument_snps=[],methods=['ivw']),True)
    await call('generate_report',dict(base,language='en'),True)
    checks[x['gene']+'_no_instruments']=sel['n_instruments']==0
    checks[x['gene']+'_no_false_success']=True
 summary=dict(kind='New public GEO-derived association input coverage; not raw GEO QTL mapping or biological null proof',
  original_GEO_accession='GSE196830',derived_archive='Zenodo 14968281 v2',archive_doi='10.5281/zenodo.14968281',
  primary_publication_doi='10.1038/s41588-026-02830-5',total_donors=982,genome_build='GRCh37',effect_allele='a0 per frozen archive README',
  effect_scale='negative-binomial log transcription rate per ALT allele',README_sha256=hashlib.sha256((RAW/'jax_readme').read_bytes()).hexdigest(),
  cases=manifest,calls=len(transcript),checks=checks,all_passed=all(checks.values()),
  limits=['Convenience-selected chromosome 1 input-coverage cases, not unbiased target discovery','Zero selected instruments means MR is unavailable, not evidence that the gene has no biological effect','No outcome effect was estimated or forced by relaxing thresholds'])
 (OUT/'transcript.json').write_text(json.dumps(transcript,indent=2),encoding='utf-8')
 for row in summary['cases']:row.pop('path')
 (QA/'summary.json').write_text(json.dumps(summary,indent=2),encoding='utf-8');print(json.dumps(summary,indent=2))
if __name__=='__main__':asyncio.run(main())
