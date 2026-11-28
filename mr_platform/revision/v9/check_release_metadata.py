"""Check current release identifiers without relabeling historical evidence."""
from pathlib import Path
import json,re,hashlib
root=Path(__file__).resolve().parents[2]
version=re.search(r'(?m)^version = "([^"]+)"',(root/'pyproject.toml').read_text()).group(1)
metadata=json.loads((root/'release_metadata.json').read_text())
assert metadata['version']==version and re.fullmatch('v'+re.escape(version)+r'(?:-r\d+)?',metadata['tag'])
assert metadata['packaging_revision']==metadata['tag']
assert str(metadata['validation_tests'])+' regression tests' in metadata['current_validation']
for rel in ['web/package.json','web/package-lock.json']:
    data=json.loads((root/rel).read_text());assert data['version']==version
    if 'packages' in data:assert data['packages']['']['version']==version
fixed=json.loads((root/'fixed_attachment_metadata.json').read_text())
assert fixed['version']==version and fixed['tag']==metadata['tag']
assert fixed['repository_url']=='https://github.com/rainlove1101/causal-mcp'
assert fixed['status'] in {'public repository release; fixed attachment built from this tag','immutable tagged software attachment; public status recorded separately'}
publication=json.loads((root/'publication_manifest.json').read_text())
assert publication['version']==version and publication['tag']==metadata['tag']
assert not {'statistical_functions_unchanged','guide_correction','dependency_lock_correction'} & set(publication)
for name,digest in publication['current_module_sha256'].items():
    assert hashlib.sha256((root/'src/mr_analysis_mcp'/name).read_bytes()).hexdigest()==digest,name
for record in publication['verified_unchanged_module_scopes']:
    assert record['current_sha256']==publication['current_module_sha256'][record['module']]
    assert record['current_sha256']==record['baseline_sha256']
assert publication['publication_state_at_packaging']['state']=='local_candidate'
assert 'Current fixed release' not in (root/'README.md').read_text(encoding='utf8')
print(json.dumps({'all_passed':True,'version':version,'tag':metadata['tag'],'validation_tests':metadata['validation_tests'],'current_hash_scopes_verified':True}))
