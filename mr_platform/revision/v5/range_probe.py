from pathlib import Path
import requests,json,gzip,struct
OUT=Path(__file__).parent/'qa/extension_sources'
OUT.mkdir(parents=True,exist_ok=True)
urls={
 '1kg_v5b_header':'https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr1.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz',
 'jax_zip_tail':'https://zenodo.org/api/records/14968281/files/negbinom_sumstats.zip/content'}
for name,url in urls.items():
 r=requests.get(url,headers={'Range':'bytes=0-131071' if name.startswith('1kg') else 'bytes=-131072','Accept-Encoding':'identity'},stream=True,timeout=30)
 status=dict(name=name,url=url,status=r.status_code,content_range=r.headers.get('Content-Range'),length=r.headers.get('Content-Length'))
 if r.status_code==206:
  b=r.content;(OUT/name).write_bytes(b);status['received_bytes']=len(b)
 r.close();print(json.dumps(status),flush=True)
