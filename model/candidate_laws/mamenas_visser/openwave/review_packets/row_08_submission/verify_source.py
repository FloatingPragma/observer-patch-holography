"""Verify archived source bytes without importing executable model code."""
from pathlib import Path
from hashlib import sha256
import json
import tarfile

HERE=Path(__file__).resolve().parent

def verify():
    v=json.loads((HERE/'SOURCE_VERSION.json').read_text())
    a=json.loads((HERE/'SOURCE_ARCHIVE.json').read_text())
    if sha256((HERE/'source.tar.gz').read_bytes()).hexdigest()!=a['sha256']:raise ValueError('Source archive digest changed')
    with tarfile.open(HERE/'source.tar.gz','r:gz') as archive:
        rows=[r for r in archive.getmembers() if not r.isdir()]
        names=[r.name for r in rows]
        if len(names)!=len(set(names)) or set(names)!=set(v['files'])|set(v['symlinks']):raise ValueError('Source closure changed')
        for name,digest in v['files'].items():
            r=archive.getmember(name)
            if not r.isfile() or sha256(archive.extractfile(r).read()).hexdigest()!=digest:raise ValueError('Changed source: '+name)
        for name,target in v['symlinks'].items():
            r=archive.getmember(name)
            if not r.issym() or r.linkname!=target:raise ValueError('Changed source alias: '+name)
    return len(v['files'])

if __name__=='__main__':print(f'Verified {verify()} source files and preserved aliases')
