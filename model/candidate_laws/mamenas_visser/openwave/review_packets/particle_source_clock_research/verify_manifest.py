"""Verify the sealed local research payload without importing its producers."""
from hashlib import sha256
from pathlib import Path

root=Path(__file__).resolve().parent
rows=(root/'MANIFEST.sha256').read_text().splitlines()
for row in rows:
    digest,name=row.split('  ',1);path=(root/name).resolve()
    if not path.is_relative_to(root) or not path.is_file() or sha256(path.read_bytes()).hexdigest()!=digest:
        raise SystemExit('Manifest mismatch: '+name)
print(f'Verified {len(rows)} payload files')
