"""Verify exactly which local records the lower bounds compare, including the opening."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent


def acquire():
    import numpy as np

    A = run_path(str(HERE.parent / "acquire.py"))
    T = run_path(str(HERE / "timing.py"))
    plan = T["PLAIN"] + T["FULL"] + T["SIX_PAIRS"]
    saved = {}
    for ordinary, twin in zip(
        A["S"]["sources"](), A["peer_openings"](8, 65), strict=True
    ):
        mesh, rev, label, src, _ = ordinary
        if label != "3,3,0,0,0":
            continue
        idx, r, name, t = twin
        assert (rev, label) == (r, name)
        copies = [(np.arange(mesh.sink + 1), src), (idx, t)]
        A["compare"](copies)
        results = {}
        for key in sorted({k for pair in plan for k in pair}):
            runs = copies
            for donor in key:
                runs = A["fork"](runs, [donor])
                A["release"](runs, donor, rev)
                A["compare"](runs)
            results[",".join(map(str, key))] = [list(b.journal(65)) for _, b in runs]
        saved[rev] = results
    assert saved[True] == saved[False]
    return json.dumps(saved[False], sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes the archive once.")
    raw = acquire()
    path = HERE / "prefixes.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print("Both traversals", sha256(raw).hexdigest())
