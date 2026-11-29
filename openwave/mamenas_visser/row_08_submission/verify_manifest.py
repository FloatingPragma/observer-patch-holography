"""Verify the complete payload, excluding only its own manifest and root review."""
from pathlib import Path
from hashlib import sha256

HERE=Path(__file__).resolve().parent
EXCLUDED={'MANIFEST.sha256','REVIEW.md','REVIEW.json'}
rows=[r.split('  ',1) for r in (HERE/'MANIFEST.sha256').read_text().splitlines()]
names=[r[1] for r in rows]
actual={p.relative_to(HERE).as_posix() for p in HERE.rglob('*') if p.is_file() and p.relative_to(HERE).as_posix() not in EXCLUDED}
if len(names)!=len(set(names)) or set(names)!=actual:raise SystemExit('Payload file set differs from manifest')
for digest,name in rows:
    p=(HERE/name).resolve()
    if not p.is_relative_to(HERE) or not p.is_file() or sha256(p.read_bytes()).hexdigest()!=digest:raise SystemExit('Changed payload: '+name)
print(f'Verified {len(rows)} complete payload files')
