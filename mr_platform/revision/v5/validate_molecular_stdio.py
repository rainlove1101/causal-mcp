"""Replay archived real-origin PCSK9/IL6R inputs over MCP; no live acquisition.

Raw/prepared association rows and full tool transcripts stay outside the
redistributable source tree. This is workflow verification, not new discovery.
"""
from pathlib import Path
import os,sys,json,asyncio,hashlib
import numpy as np,pandas as pd
from mcp import ClientSession,StdioServerParameters
from mcp.client.stdio import stdio_client
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT.parent/'mr_platform/results/sourcev5_v0112_validation_20261128';OUT.mkdir(parents=True,exist_ok=True)
PUBLIC=Path(__file__).parent/'qa/molecular';PUBLIC.mkdir(parents=True,exist_ok=True)
RAW=ROOT.parent/'mr_platform/data/external_pqtl';PRE=RAW/'processed'
def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for block in iter(lambda:f.read(1<<20),b''):h.update(block)
 return h.hexdigest()
def prepare(gene):
 folder=OUT/gene;folder.mkdir(exist_ok=True)
 paths=[PRE/f'{gene.lower()}_ukbppp_cis_pqtl.csv',PRE/f'{gene.lower()}_ieu-a-7_opengwas_region.csv']
 frames=[];counts=[]
 for i,p in enumerate(paths):
  d=pd.read_csv(p);n=len(d)
  if 'pos' not in d:d['pos']=d['position']
  if 'pval' not in d:d['pval']=d['p']
  # Ambiguous position IDs (multi-allelic loci) are all removed before joining.
  d=d[~d.rsid.duplicated(keep=False)].copy();unique=len(d)
  mask=d.ea.isin(list('ACGT'))&d.oa.isin(list('ACGT'))&(d.ea!=d.oa)&np.isfinite(d.beta)&np.isfinite(d.se)&(d.se>0)&d.pval.between(0,1)&d.eaf.between(0,1)
  d=d[mask].copy();frames.append(d);counts.append(dict(raw_rows=n,after_unique_position_id=unique,valid_biallelic_rows=len(d)))
 paths_out=[folder/f'{gene}.csv',folder/'outcome.csv']
 for d,p in zip(frames,paths_out):d[['rsid','chr','pos','ea','oa','eaf','beta','se','pval']].to_csv(p,index=False)
 spec={'PCSK9':('syn51468818','PCSK9_Q8NBP7_OID20235_v1_Cardiometabolic.tar',54500000,56500000),
       'IL6R':('syn51470461','IL6R_P08887_OID20385_v1_Cardiometabolic.tar',153400000,155500000)}[gene]
 tar=RAW/'ukb_ppp'/spec[1]
 meta=dict(gene=gene,accession=spec[0],source_url=f'https://www.synapse.org/Synapse:{spec[0]}',outcome_accession='ieu-a-7',
  input_mode='archival real-origin replay; no new data acquisition or independent biological replication',
  genome_build='GRCh37; significant candidate coordinates and allele pairs checked against IGSR phase 3 v5b GRCh37',
  effect_scales={'protein':'linear, archived normalized protein effect','outcome':'log_odds'},
  exposure_n=int(frames[0]['n'].median()),outcome_n=int(frames[1]['n'].median()),
  raw_archive={'filename':tar.name,'bytes':tar.stat().st_size,'sha256':sha(tar)},
  processed_inputs=[dict(filename=p.name,sha256=sha(p),**c) for p,c in zip(paths,counts)],
  prepared_inputs=[dict(filename=p.name,sha256=sha(p)) for p in paths_out],
  region={'chromosome':'1','start':spec[2],'end':spec[3]})
 return folder,meta
async def main():
 prepared=[prepare(g) for g in ['PCSK9','IL6R']]
 env=dict(os.environ,PYTHONPATH=str(ROOT/'src'),PYTHONUTF8='1',CAUSAL_MCP_ALLOW_SERVER_TOKEN='0',
  CAUSAL_MCP_AUDIT_DIR=str(OUT/'audit'),SESSION_DIR=str(OUT/'sessions'),GWAS_CACHE_DIR=str(OUT/'cache'))
 env.pop('OPENGWAS_JWT',None)
 transcript=[];results=[];checks={}
 try:
  async with stdio_client(StdioServerParameters(command=sys.executable,args=['-m','mr_analysis_mcp.server'],env=env)) as (r,w):
   async with ClientSession(r,w) as client:
    init=await client.initialize();tools=(await client.list_tools()).tools
    async def call(name,args,error=False):
     response=await client.call_tool(name,args);p=json.loads(response.content[0].text)
     transcript.append(dict(tool=name,arguments=args,isError=response.isError,result=p))
     assert bool(response.isError)==error,p
     return p
    for folder,meta in prepared:
     gene=meta['gene'];sid=(await call('create_session',{'study_title':f'{gene} archival molecular workflow replay — sourcev4'}))['session_id']
     base={'session_id':sid}
     await call('search_qtl',dict(base,qtl_dir=str(folder),keyword=gene))
     qtl=await call('fetch_qtl',dict(base,qtl_dir=str(folder),feature_id=gene,source='UKB-PPP',sample_size=meta['exposure_n'],genome_build='GRCh37',effect_scale='linear'))
     outid=f'archived_CHD_{gene}'
     await call('import_summary_statistics',dict(base,path=str(folder/'outcome.csv'),dataset_id=outid,accession='ieu-a-7',source_url='https://opengwas.io/datasets/ieu-a-7',genome_build='GRCh37',effect_scale='log_odds'))
     expid='qtl:'+gene
     selection=await call('select_instruments',dict(base,exposure_gwas_id=expid,outcome_gwas_id=outid,clumping='local_reference',ld_reference_path=str(OUT/'ld'/f'{gene}_ld.npz'),ld_clump_kb=10000,ld_r2_threshold=.001,p_threshold=5e-8,f_stat_threshold=10,steiger_filter=False,sample_size_exposure=meta['exposure_n'],sample_size_outcome=meta['outcome_n']))
     snps=[x['rsid'] for x in selection['instruments']];assert snps
     await call('harmonise_data',dict(base,exposure_gwas_id=expid,outcome_gwas_id=outid,proxy_lookup=False))
     mrargs=dict(base,feature_id=gene,outcome_gwas_id=outid,instrument_snps=snps,selection_id=selection['selection_id'],methods=['ivw','weighted_median'],seed=20261123,n_bootstrap=2000,outcome_is_binary=True)
     mr=await call('run_qtl_mr',mrargs);aid=mr['_audit']['analysis_id']
     await call('run_qtl_mr',dict(mrargs,methods=[]),True)
     # Repeat scientific computation produces the same result hash.
     repeat=await call('run_qtl_mr',mrargs)
     checks[gene+'_deterministic_mr']=mr['_audit']['result_sha256']==repeat['_audit']['result_sha256']
     colo=await call('run_colocalization',dict(base,analysis_id=aid,trait1_gwas_id=expid,trait2_gwas_id=outid,region=meta['region'],p1=1e-4,p2=1e-4,p12=1e-5,sd_prior1=.15,sd_prior2=.2))
     reportargs=dict(base,analysis_id=aid,coloc_result_id=colo['coloc_result_id'])
     interp=await call('interpret_results',reportargs)
     reports=[await call('generate_report',dict(reportargs,language=lang,format='md')) for lang in ['en','zh']]
     export1=await call('export_session',dict(base,format='json'))
     export2=await call('export_session',dict(base,format='json'))
     evidence=reports[0]['evidence'];used=evidence['context']['used_snps']
     checks[gene+'_selected_snps_consumed']=set(used)<=set(snps) and len(used)>0 and evidence['context']['selection']['selection_id']==selection['selection_id'] and evidence['context']['selection']['call_id']==selection['_audit']['call_id']
     checks[gene+'_dense_coloc_preserved']=colo['n_shared_variants']>len(snps)
     checks[gene+'_report_claims_equal_interpretation']=all(z['interpretation']['claims']==interp['claims'] for z in reports)
     checks[gene+'_bound_evidence']=evidence['colocalization']['analysis_id']==aid and evidence['colocalization']['call_ids']==[colo['_audit']['call_id']] and set(used)<=set(evidence['colocalization']['covered_mr_snps']) and evidence['colocalization']['data_fingerprints']==evidence['context']['data_fingerprints'] and evidence['colocalization']['data_provenance']==evidence['context']['data_provenance']
     checks[gene+'_immutable_reports']=reports[0]['report_path']!=reports[1]['report_path'] and all(sha(z['report_path'])==z['report_sha256'] for z in reports)
     checks[gene+'_immutable_exports']=export1['export_path']!=export2['export_path'] and sha(export1['export_path'])==export1['sha256']
     results.append(dict(**meta,session_id=sid,analysis_id=aid,qtl_variants=qtl['n_variants'],selected_n=len(snps),used_n=len(used),dense_shared_n=colo['n_shared_variants'],
      selected_snps=snps,used_snps=used,
      selection_backend=selection['diagnostic'].get('local_ld_reference',{}).get('backend',selection['diagnostic']['clumping_method']),selection_diagnostics=selection['diagnostic'],
      mr={k:mr[k] for k in ['primary_method','primary_beta','primary_se','primary_pval','diagnostics','results']},coloc={k:v for k,v in colo.items() if not k.startswith('_') and k not in ['best_snp']},
      call_ids=[z['result']['_audit']['call_id'] for z in transcript if z['arguments'].get('session_id')==sid and '_audit' in z['result']],
      report_artifacts=[dict(path=Path(z['report_path']).name,sha256=z['report_sha256']) for z in reports]))
 finally:
  (OUT/'transcript.json').write_text(json.dumps(transcript,indent=2,ensure_ascii=False),encoding='utf-8')
 summary=dict(kind='Archival molecular MCP workflow replay; not independent biological validation',protocol_version=init.protocolVersion,tool_count=len(tools),calls=len(transcript),checks=checks,all_passed=all(checks.values()),results=results,
  private_trace_directory=str(OUT),limits=['Original UKB-PPP and CHD associations are archived; new IGSR reference acquisition is independent of outcome effects; no new target-discovery claim','Dense locus ABF assumes at most one causal variant per trait','Full association rows and transcripts excluded from redistributable source package'])
 (PUBLIC/'summary.json').write_text(json.dumps(summary,indent=2,ensure_ascii=False),encoding='utf-8')
 print(json.dumps({k:v for k,v in summary.items() if k!='results'},indent=2));assert len(results)==2 and summary['all_passed']
if __name__=='__main__':asyncio.run(main())
