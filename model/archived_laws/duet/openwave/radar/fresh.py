"""Fixed fresh panel for the two opposite turn responses."""

import gzip
from pathlib import Path

from ..frames import launch

OUT = Path(__file__).with_suffix(".json.gz")
START = launch.N + launch.HOLDOUT
N = 192

if __name__ == "__main__":
    assert START == 144
    raw = launch.generate(START, N)
    if not OUT.exists():
        with OUT.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(OUT.read_bytes()) == raw
    print(launch.sha256(raw).hexdigest())
