"""Verify the exact local filing payload, without model or reviewer imports."""
from hashlib import sha256
from pathlib import Path

root=Path(__file__).resolve().parent
lines=(root/'MANIFEST.sha256').read_text().splitlines()
for line in lines:
    digest,name=line.split('  ',1);path=(root/name).resolve()
    if not path.is_relative_to(root) or not path.is_file() or sha256(path.read_bytes()).hexdigest()!=digest:
        raise SystemExit('Manifest mismatch: '+name)
print(f'Verified {len(lines)} payload files')
