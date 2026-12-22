"""Freeze a draft; an existing outgoing scientific review requires a fresh audit."""
from hashlib import sha256
from pathlib import Path

HERE=Path(__file__).resolve().parent
if (HERE/'REVIEW.json').exists() or (HERE/'REVIEW.md').exists():
    raise SystemExit('A bound review exists: preserve it and request a fresh exact-version audit.')
rows=[]
for path in sorted(HERE.rglob('*')):
    if path.is_file() and path.relative_to(HERE).as_posix() not in ('MANIFEST.sha256','REVIEW.md','REVIEW.json'):
        rows.append(sha256(path.read_bytes()).hexdigest()+'  '+path.relative_to(HERE).as_posix()+'\n')
(HERE/'MANIFEST.sha256').write_text(''.join(rows))
print(f'Frozen {len(rows)} payload files; no scientific or release approval is implied.')
