"""Hold the donor and vacancy fixed after four different preceding free flights."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
ACQUIRE = run_path(str(HERE.parent / "acquire.py"))

if __name__ == "__main__":
    options = set(sys.argv[1:])
    if not __debug__ or options - {"--record", "--amounts"}:
        raise SystemExit("Enable assertions.")
    data = {
        level: ACQUIRE["capture"](
            level, late=True, controls=True, amounts="--amounts" in options
        )
        for level in (1, 2)
    }
    raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
    path = HERE / ("amounts.json.gz" if "--amounts" in options else "controls.json.gz")
    if "--record" in options:
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
