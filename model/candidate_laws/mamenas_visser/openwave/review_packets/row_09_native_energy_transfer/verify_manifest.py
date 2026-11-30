"""Fail-closed local payload integrity check."""
from hashlib import sha256
from pathlib import Path
root=Path(__file__).resolve().parent
entries=(root/'MANIFEST.sha256').read_text().splitlines()
for entry in entries:
    expected,name=entry.split('  ',1)
    path=(root/name).resolve()
    if not path.is_relative_to(root) or not path.is_file() or sha256(path.read_bytes()).hexdigest()!=expected:
        raise SystemExit('Manifest mismatch: '+name)
print(str(len(entries))+' local supplement files verified; full OW-09 HOLD.')
