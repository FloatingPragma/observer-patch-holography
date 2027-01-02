"""Register the two reports on the nine purchases in both traversal orders."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parents[1] / "listener_native.py"))
SOURCE = run_path(str(HERE.parents[1] / "source.py"))
PAIRS = ((112, 75), (112, 81), (54, 75), (54, 81))
PLANS = {f"{u}-50": ((46, 14, 1), (None, u, 1), (None, 50, 1)) for u in (12, 25, 27)}


def collect():
    words, reports = {}, {}
    for pair in PAIRS:
        for reverse in (False, True):
            rows = LAB["record"](reverse, False, pair, transfers=PLANS, grant_at=(233, 5, 2))
            assert rows.keys() == {SOURCE[arm] for arm in "ABC"}
            for arm in "ABC":
                for tag, row in rows[SOURCE[arm]].items():
                    key = arm+"/"+tag
                    read = row.pop("front")
                    assert words.setdefault(key, row) == row
                    traces = reports.setdefault(key, {})
                    for u, v in (pair, pair[::-1]):
                        assert traces.setdefault(f"{u}-{v}", read[str(u)]) == read[str(u)]
        print("Verified", pair, flush=True)
    assert len(words) == 9
    # The A and B signed books are already held in insert and answer.
    peer = run_path(str(HERE / "peer.py"))
    first = peer["READER"]["archive"]()
    _, second, *_ = peer["ANS"]["archive"]()
    for tag in PLANS:
        assert words.pop("A/"+tag) == first[tag][1]
        assert words.pop("B/"+tag) == second["B/0/02/"+tag]
    return json.dumps([words, reports], sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive once.")
    raw = collect()
    path = HERE / "order.json.gz"
    if "--record" in sys.argv and not path.exists():
        with path.open("xb") as file:
            file.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
