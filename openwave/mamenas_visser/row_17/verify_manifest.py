"""Verify the complete packet and reject changed, missing or unlisted files."""
from hashlib import sha256
from pathlib import Path

root = Path(__file__).resolve().parent
manifest = root / "MANIFEST.sha256"
listed = {}
for line in manifest.read_text().splitlines():
    digest, path = line.split("  ", 1)
    listed[path] = digest
actual = {p.relative_to(root).as_posix(): sha256(p.read_bytes()).hexdigest()
          for p in root.rglob("*") if p.is_file() and p != manifest and "__pycache__" not in p.parts}
if listed != actual:
    raise SystemExit("FAIL: packet contents or filenames differ from the manifest")
print(f"Verified {len(listed)} packet files.")
