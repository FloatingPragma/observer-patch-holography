"""Release on each of nine successive marks of P's existing payer."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
collect = run_path(str(HERE.parent / "acquire.py"))["collect"]
if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = {}
    for w in (14, 18):
        levels = {}
        for q in range(3, 12):
            panel = collect(w, (2, 3, 3), (22,), release_mark=q)
            if q == 3:
                roster = panel["roster"]
            assert roster == panel["roster"]
            levels[str(q)] = panel["trials"]
        data[str(w)] = dict(roster=roster, triggers=levels)
    raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print(
        "Nine paid release phases, four source/guide preparations and both collars reproduced."
    )
