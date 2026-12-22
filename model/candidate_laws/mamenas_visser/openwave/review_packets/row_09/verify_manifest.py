"""Read-only verification of the bound author payload; audit records are separate."""
from hashlib import sha256
from pathlib import Path

ROOT=Path(__file__).resolve().parent
for line in (ROOT/'MANIFEST.sha256').read_text().splitlines():
    digest,name=line.split('  ',1)
    path=(ROOT/name).resolve()
    if not path.is_relative_to(ROOT) or not path.is_file():
        raise SystemExit('Missing or unsafe manifest entry: '+name)
    if sha256(path.read_bytes()).hexdigest()!=digest:
        raise SystemExit('Changed payload: '+name)
print('Author payload manifest verified; full-criterion disposition is in CHECKLIST.md.')
