"""Read an HTTP ZIP central directory without retrieving the 20 GB archive."""
from pathlib import Path
import json, struct, requests

OUT = Path(__file__).parent / 'qa/extension_sources'
URL = 'https://zenodo.org/api/records/14968281/files/negbinom_sumstats.zip/content'

def fetch(start, end):
    r = requests.get(URL, headers={'Range': f'bytes={start}-{end}', 'Accept-Encoding': 'identity'}, stream=True, timeout=60)
    if r.status_code != 206:
        r.close()
        raise RuntimeError(f'Byte-range service required, received {r.status_code}')
    if r.headers.get('Content-Range', '').split('/')[0] != f'bytes {start}-{end}':
        r.close()
        raise RuntimeError('Incorrect range returned')
    result = r.content
    r.close()
    if len(result) != end-start+1:
        raise RuntimeError('Truncated range')
    return result

if __name__ == '__main__':
    tail = (OUT/'jax_zip_tail').read_bytes()
    z = struct.unpack_from('<4sQ2H2L4Q', tail, tail.rfind(b'PK\x06\x06'))
    size, start = z[-2:]
    path = OUT/'jax_zip_directory'
    if not path.exists():
        path.write_bytes(fetch(start, start+size-1))
    b = path.read_bytes()
    i, entries = 0, []
    while i < len(b):
        v = struct.unpack_from('<4s6H3L5H2L', b, i)
        assert v[0] == b'PK\x01\x02'
        name = b[i+46:i+46+v[10]].decode()
        extra = b[i+46+v[10]:i+46+v[10]+v[11]]
        uncomp, comp, offset = v[9], v[8], v[16]
        j = 0
        while j < len(extra):
            tag, n = struct.unpack_from('<HH', extra, j)
            if tag == 1:
                k = j+4
                for field in ('uncomp','comp','offset'):
                    if locals()[field] == 0xffffffff:
                        value = struct.unpack_from('<Q', extra, k)[0]; k += 8
                        if field == 'uncomp': uncomp = value
                        elif field == 'comp': comp = value
                        else: offset = value
            j += 4+n
        entries.append(dict(name=name, compressed=comp, uncompressed=uncomp, offset=offset, method=v[4],crc32=v[7]))
        i += 46+v[10]+v[11]+v[12]
    (OUT/'jax_zip_members.json').write_text(json.dumps(entries, indent=2))
    print(json.dumps(dict(n_members=len(entries), candidates=[e for e in entries if 'IL6R' in e['name'] or 'CD4' in e['name']][:15], first=entries[:5]), indent=2))
