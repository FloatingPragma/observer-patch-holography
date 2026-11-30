"""Verify payload coverage using the shared preparation/bundle custody rules."""
from pathlib import Path
import importlib.util

HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('package_verifier', HERE/'verify_package.py')
verifier=importlib.util.module_from_spec(spec)
spec.loader.exec_module(verifier)
result=verifier.check(HERE, require_review=False)
print(f'Verified {result["payload_files"]} complete payload files')
