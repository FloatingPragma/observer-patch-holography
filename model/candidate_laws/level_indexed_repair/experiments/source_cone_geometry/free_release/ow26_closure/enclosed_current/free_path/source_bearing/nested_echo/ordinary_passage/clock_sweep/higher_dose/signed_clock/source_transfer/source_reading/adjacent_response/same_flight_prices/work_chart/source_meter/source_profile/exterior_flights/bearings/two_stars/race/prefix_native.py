"""Complete the ordinary common prefix before the paid train."""

from runpy import run_path
from pathlib import Path
import json
import gzip
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
S = A["S"]


def ac():
    rows = {}
    for mesh, reverse, label, source, pair in S["sources"]():
        b = {
            str(int(h)): source.words(int(h)).tobytes().hex()
            for h in np.flatnonzero(source.credit + source.debit)
        }
        assert rows.setdefault(label, b) == b
    return rows


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record writes a new archive once.")
    raw = json.dumps(ac(), sort_keys=True, separators=(",", ":")).encode()
    out = HERE / "gateway_prefix.json.gz"
    if sys.argv[1:]:
        with out.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
    print("All three complete prefixes agree on both service traversals.")
