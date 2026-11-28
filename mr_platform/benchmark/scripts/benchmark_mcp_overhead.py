"""Matched local direct-handler versus stdio latency; no remote data or LLM."""
import asyncio
import json
import os
from pathlib import Path
import platform
import sys
import time
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'src'))
import numpy as np
import pandas as pd
from mcp import ClientSession, StdioServerParameters
from mcp.client.stdio import stdio_client
from mr_analysis_mcp import server


async def main():
    out=ROOT/'revision/v4/qa/overhead'
    out.mkdir(parents=True,exist_ok=True)
    env=dict(os.environ,PYTHONPATH=str(ROOT/'src'),CAUSAL_MCP_AUDIT_DIR=str(out/'stdio_audit'),
             GWAS_CACHE_DIR=str(out/'cache'),SESSION_DIR=str(out/'sessions'))
    os.environ['CAUSAL_MCP_AUDIT_DIR']=str(out/'direct_audit')
    rows=[]
    t=time.perf_counter()
    async with stdio_client(StdioServerParameters(command=sys.executable,args=['-m','mr_analysis_mcp.server'],env=env)) as (r,w):
        async with ClientSession(r,w) as client:
            await client.initialize()
            startup=time.perf_counter()-t
            for n in [20,200,2000]:
                for name,beta,se in [('exposure',np.linspace(.1,.3,n),.01),('outcome',np.linspace(.03,.09,n),.02)]:
                    frame=pd.DataFrame({'rsid':[f'rs{i}' for i in range(n)],'ea':'A','oa':'G','beta':beta,'se':se,'pval':1e-12})
                    path=out/f'{name}_{n}.csv'
                    frame.to_csv(path,index=False)
                    server.loaded_gwas[name]=frame
                    result=await client.call_tool('import_summary_statistics',dict(path=str(path),dataset_id=name,
                        accession='SYNTHETIC',source_url='urn:benchmark',genome_build='GRCh37',effect_scale='linear'))
                    assert not result.isError
                args=dict(exposure_gwas_id='exposure',outcome_gwas_id='outcome',methods=['ivw'])
                for transport in ['direct','stdio']:
                    for repeat in range(6):
                        t=time.perf_counter()
                        if transport=='direct':
                            payload=json.loads((await server.call_tool('run_mr',args))[0].text)
                        else:
                            result=await client.call_tool('run_mr',args)
                            assert not result.isError
                            payload=json.loads(result.content[0].text)
                        rows.append(dict(n_snps=n,transport=transport,repeat=repeat,
                                         warm=repeat>0,elapsed_seconds=time.perf_counter()-t,
                                         primary_beta=payload['primary_beta']))
    frame=pd.DataFrame(rows)
    frame.to_csv(out/'runtime_raw.csv',index=False)
    summary=frame[frame.warm].groupby(['n_snps','transport']).elapsed_seconds.agg(['median','min','max']).reset_index()
    summary.to_csv(out/'runtime_summary.csv',index=False)
    (out/'environment.json').write_text(json.dumps(dict(startup_seconds=startup,python=sys.version,
        platform=platform.platform(),memory='Not measured; no peak-memory or multi-user scalability claim',
        design='Same engine, validation and audit; 1 warmup plus 5 sequential replicates per size and path'),indent=2),encoding='utf-8')
    print(summary.to_string(index=False))
    print('Startup seconds',startup)

if __name__=='__main__':
    asyncio.run(main())
