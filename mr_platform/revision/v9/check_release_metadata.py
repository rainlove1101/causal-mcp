"""Check current release identifiers without relabeling historical evidence."""
from pathlib import Path
import json,re
root=Path(__file__).resolve().parents[2]
version=re.search(r'(?m)^version = "([^"]+)"',(root/'pyproject.toml').read_text()).group(1)
metadata=json.loads((root/'release_metadata.json').read_text())
assert metadata['version']==version and metadata['tag']=='v'+version
assert str(metadata['validation_tests'])+' regression tests' in metadata['current_validation']
for rel in ['web/package.json','web/package-lock.json']:
    data=json.loads((root/rel).read_text());assert data['version']==version
    if 'packages' in data:assert data['packages']['']['version']==version
fixed=json.loads((root/'fixed_attachment_metadata.json').read_text())
assert fixed['version']==version and fixed['tag']=='v'+version
assert fixed['repository_url']=='https://github.com/rainlove1101/causal-mcp'
assert fixed['status'] in {'public repository release; fixed attachment built from this tag','immutable tagged software attachment; public status recorded separately'}
publication=json.loads((root/'publication_manifest.json').read_text())
assert publication['version']==version and publication['tag']=='v'+version
print(json.dumps({'all_passed':True,'version':version,'tag':'v'+version,'validation_tests':metadata['validation_tests']}))
