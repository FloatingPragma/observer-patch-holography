"""Intervene outside the matched funded past of 35. Repeat on both traversals."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "acquire.py"))
M = P["M"]


def collect():
    anchors = (None, *P["PEERS"])
    openings = [P["openings"](h, 0) for h in anchors]
    results = {}
    for views in zip(*openings, strict=True):
        _, reverse, label, _ = views[0]
        if label != "4,0,1,0,1":
            continue
        assert all((rev, key) == (reverse, label) for _, rev, key, _ in views)
        initial = [(idx, b) for idx, _, _, b in views]
        M["compare"](initial)
        for site in [90, 46, 69, 96]:
            copies = M["fork"](initial, [site])
            b = copies[0][1]
            k = int(b.credit[site] + b.debit[site])
            approach = M["release"](copies, site, reverse)
            M["compare"](copies)
            assert list(b.funding_log[site, k]) == [1]
            row = P["trial"](copies, reverse, "52late")
            key = str(site)
            value = [k, approach, row]
            assert results.setdefault(key, value) == value
            print(
                reverse,
                site,
                k,
                "".join(map(str, bytes.fromhex(row[0]["35"]))),
                flush=True,
            )
    assert len(results) == 4
    return json.dumps(results, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record saves one archive.")
    raw = collect()
    path = HERE / "outside.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as file:
            file.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
