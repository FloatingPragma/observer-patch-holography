"""Read-only verification of the final local Git objects, packets and downloads."""
from pathlib import Path
from hashlib import sha256
import json
import subprocess

HERE=Path(__file__).resolve().parent
REPO=HERE.parents[2]


def git(*args):
    return subprocess.check_output(['git',*args],cwd=REPO)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def verify():
    receipt=json.loads((HERE/'DELIVERY.json').read_text());commit=receipt['publication_commit']
    assert git('rev-parse',commit+'^').decode().strip()==receipt['source_commit']
    assert git('rev-parse',commit+'^{tree}').decode().strip()==receipt['publication_tree']
    changed=git('diff','--name-only',receipt['reviewed_payload_tree'],commit).decode().splitlines()
    assert set(changed)==set(receipt['only_post_review_changes'])
    assert digest(HERE/receipt['final_rer_diff'])==receipt['final_rer_diff_sha256']
    for name,entry in receipt['packets'].items():
        root=REPO/'openwave/mamenas_visser'/name
        assert digest(root/'MANIFEST.sha256')==entry['manifest_sha256']
        lines=[line.split('  ',1) for line in (root/'MANIFEST.sha256').read_text().splitlines()]
        names={name for checksum,name in lines}
        actual={p.relative_to(root).as_posix() for p in root.rglob('*') if p.is_file() and p.relative_to(root).as_posix() not in {'MANIFEST.sha256','REVIEW.md','REVIEW.json'}}
        assert names==actual and len(names)==len(lines)
        for checksum,name in lines:
            path=root/name;assert path.resolve().is_relative_to(root.resolve())
            assert digest(path)==checksum
            assert sha256(git('show',commit+':'+path.relative_to(REPO).as_posix())).hexdigest()==checksum
        for name,checksum in entry['review_files'].items():
            assert digest(root/name)==checksum
            assert sha256(git('show',commit+':'+(root/name).relative_to(REPO).as_posix())).hexdigest()==checksum
    for name,entry in receipt['archives'].items():
        path=(REPO/entry['path']).resolve();assert path.is_relative_to(REPO)
        assert digest(path)==entry['sha256'] and path.stat().st_size==entry['bytes']
    for name,checksum in receipt['external_review_inputs'].items():
        assert digest(HERE/name)==checksum
    version=json.loads((REPO/'openwave/mamenas_visser/row_08_submission/SOURCE_VERSION.json').read_text())
    for path,checksum in version['files'].items():
        assert sha256(git('show',commit+':'+path)).hexdigest()==checksum
    manifest=HERE/'DELIVERY_MANIFEST.sha256'
    rows=[line.split('  ',1) for line in manifest.read_text().splitlines()]
    assert {p.relative_to(HERE).as_posix() for p in HERE.rglob('*') if p.is_file() and p!=manifest}=={name for checksum,name in rows}
    for checksum,name in rows:assert digest(HERE/name)==checksum
    print(json.dumps({'verified':True,'source_commit':receipt['source_commit'],'publication_commit':commit,'packet_payload_files':sum(p['payload_files'] for p in receipt['packets'].values()),'source_files':len(version['files']),'downloads':list(receipt['archives']),'filing_status':'HOLD; release and public timing/source/simulator gates remain'},indent=2))


if __name__=='__main__':verify()
