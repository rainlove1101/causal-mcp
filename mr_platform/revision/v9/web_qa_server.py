"""Local-only synthetic browser integration harness; never deploy this launcher.

For its two declared synthetic fixture IDs only, the harness explicitly grants
allow_demo=true on fetch. The audited call retains that permission. Production
browser requests receive no such permission or fixture catalog.
"""
from pathlib import Path
import sys, os, numpy as np, pandas as pd
from scipy.stats import norm
from http.server import ThreadingHTTPServer
root=Path(__file__).resolve().parents[2];sys.path.insert(0,str(root/'src'))
out=Path(__file__).parent/'qa/browser';out.mkdir(parents=True,exist_ok=True)
os.environ['SESSION_DIR']=str(out/'sessions');os.environ['CAUSAL_MCP_AUDIT_DIR']=str(out/'audit')
from mr_analysis_mcp import server, http_bridge
from mr_analysis_mcp.data.gwas_data import GWASMetadata

x=np.linspace(.08,.25,20);noise=np.random.default_rng(20261114).normal(0,.008,20)
tables={}
for key,b,se in [('qa-browser-exposure',x,.01),('qa-browser-outcome',.3*x+noise,.02)]:
    frame=pd.DataFrame({'rsid':[f'rs{i}' for i in range(20)],'ea':'A','oa':'G','beta':b,'se':se,
      'pval':2*norm.sf(abs(b/se)),'chr':1,'pos':np.arange(20)*2000000+1})
    frame.attrs={'provenance':{'data_mode':'synthetic-demo','accession':'SYNTHETIC-BROWSER-QA',
      'source_url':'urn:causal-mcp:synthetic-browser-fixture','genome_build':'GRCh37','effect_scale':'linear','association_scope':'unfiltered-associations'}}
    tables[key]=frame
    server.WELL_KNOWN_GWAS[key]=GWASMetadata(key,'Browser fixture '+('exposure' if key.endswith('exposure') else 'outcome'),'Software test',2026,20000,20,'European','local',unit='linear')
class FixtureDB:
    def load(self,key): return tables[key].copy() if key in tables else None
server._get_local_gwas_db=lambda:FixtureDB()
original=server.call_tool
async def permitted_fixture_call(name, arguments):
    if name=='fetch_gwas' and arguments.get('gwas_id') in tables:
        arguments=dict(arguments,allow_demo=True)
    return await original(name,arguments)
http_bridge.call_tool=permitted_fixture_call
print('Synthetic browser QA harness on 127.0.0.1:8765; fixture provenance and explicit permission retained.',flush=True)
ThreadingHTTPServer(('127.0.0.1',8765),http_bridge.CausalMcpHandler).serve_forever()
