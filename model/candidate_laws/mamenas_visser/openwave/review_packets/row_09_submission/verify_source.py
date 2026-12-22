"""Verify the archived numerical/proof source against its nominated Git version."""
from hashlib import sha256
import json
from pathlib import Path
import tarfile

root=Path(__file__).resolve().parent


def verify():
    version=json.loads((root/'SOURCE_VERSION.json').read_text())
    with tarfile.open(root/'source.tar.gz','r:gz') as archive:
        members=archive.getmembers();names=[m.name for m in members]
        expected={'source/'+p for p in version['files']}|{'source/'+p for p in version['symlinks']}
        if len(names)!=len(set(names)) or set(names)!=expected:raise ValueError('Changed nominated source alphabet')
        for name,digest in version['files'].items():
            member=archive.getmember('source/'+name)
            if not member.isfile() or sha256(archive.extractfile(member).read()).hexdigest()!=digest:
                raise ValueError('Nominated source mismatch: '+name)
        for name,target in version['symlinks'].items():
            member=archive.getmember('source/'+name)
            if not member.issym() or member.linkname!=target:raise ValueError('Nominated source alias mismatch: '+name)
    return len(version['files'])


if __name__=='__main__':print(f'Verified {verify()} exact nominated source files and preserved aliases')
