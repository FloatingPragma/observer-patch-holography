"""Verify the packet, including the exact file list, without rewriting evidence."""
from hashlib import sha256
from pathlib import Path

root = Path(__file__).resolve().parent
manifest = root / "MANIFEST.sha256"
paths = sorted(p for p in root.rglob("*")
               if p.is_file() and p != manifest and p.suffix != ".pyc"
               # The v4 package has its own verifier and independent manifest.
               and p.relative_to(root).parts[0] != "v4")
actual = "".join(f"{sha256(p.read_bytes()).hexdigest()}  {p.relative_to(root)}\n"
                 for p in paths)
if actual != manifest.read_text(encoding="utf-8"):
    raise SystemExit("File list or SHA-256 mismatch")
print(f"Verified {len(paths)} packet files")
