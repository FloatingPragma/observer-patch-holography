"""Fresh max-eight calibration challenge with the published gravity preparation."""

from hashlib import sha256
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = (HERE.parents[1] / "energy/rest_pair/outlet_calibration/reciprocal_bonds"
       / "extended_pickup/clock/free_return/recurrence/nearby_clocks")

if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only on first acquisition.")
    acquire = run_path(str(LAB / "acquire.py"))["acquire"]
    assert acquire(6) == json.loads(gzip.decompress((LAB / "holdout.json.gz").read_bytes()))
    data = acquire(8)
    assert len(data["cases"]) == 217
    dest = HERE / "sources.json.gz"
    if sys.argv[1:]:
        with dest.open("xb") as writer:
            text = json.dumps(data, sort_keys=True, separators=(",", ":"))
            writer.write(gzip.compress(text.encode(), mtime=0))
    assert json.loads(gzip.decompress(dest.read_bytes())) == data
    print(sha256(dest.read_bytes()).hexdigest())
