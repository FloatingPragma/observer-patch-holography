"""Freeze a draft; an existing outgoing scientific review requires a fresh audit."""
from hashlib import sha256
from pathlib import Path
import importlib.util

HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('package_verifier', HERE/'verify_package.py')
verifier=importlib.util.module_from_spec(spec)
spec.loader.exec_module(verifier)
if (HERE/'REVIEW.json').exists() or (HERE/'REVIEW.md').exists():
    raise SystemExit('A bound review exists: preserve it and request a fresh exact-version audit.')
rows=[]
for path in sorted(HERE.rglob('*')):
    if (path.is_file() and path.relative_to(HERE).as_posix() not in verifier.EXTERNAL
            and not any(part in ('__pycache__', '.pytest_cache') for part in path.parts)
            and path.name != '.DS_Store'):
        rows.append(sha256(path.read_bytes()).hexdigest()+'  '+path.relative_to(HERE).as_posix()+'\n')
(HERE/'MANIFEST.sha256').write_text(''.join(rows))
print(f'Frozen {len(rows)} payload files; no scientific or release approval is implied.')
