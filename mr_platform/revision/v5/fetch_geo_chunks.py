"""Retrieve selected genuine GEO-derived OneK1K summary-statistic ZIP members."""
from pathlib import Path
import json, struct, zlib, hashlib, pandas as pd,requests
from inspect_remote_zip import fetch

OUT=Path(__file__).parent/'qa/extension_sources'
entries=json.loads((OUT/'jax_zip_members.json').read_text())
readme=OUT/'jax_readme'
if not readme.exists():
    r=requests.get('https://zenodo.org/api/records/14968281/files/README/content',timeout=30)
    r.raise_for_status()
    if len(r.content)>100000 or 'a0: alternative allele' not in r.text:
        raise ValueError('Unexpected frozen data README')
    readme.write_bytes(r.content)
for chunk in [33,34]:
    entry=next(v for v in entries if v['name']==f'zenodo_allsumstats/CD4_NC/chr1/chunk_{chunk}.nb.cis_qtl_pairs.1.wald.parquet')
    target=OUT/f'cd4_nc_chr1_chunk_{chunk}.parquet'
    if not target.exists():
        a=entry['offset'];head=fetch(a,a+1023)
        v=struct.unpack_from('<4s5H3L2H',head)
        assert v[0]==b'PK\x03\x04' and v[3]==8
        start=a+30+v[-2]+v[-1]
        compressed=fetch(start,start+entry['compressed']-1)
        raw=zlib.decompress(compressed,-15)
        assert len(raw)==entry['uncompressed'] and zlib.crc32(raw)==entry['crc32']
        target.write_bytes(raw)
    d=pd.read_parquet(target)
    assert zlib.crc32(target.read_bytes())==entry['crc32']
    print(json.dumps(dict(chunk=chunk,columns=d.columns.tolist(),shape=d.shape,head=d.head(2).to_dict('records'),
      sha256=hashlib.sha256(target.read_bytes()).hexdigest()),default=str),flush=True)
