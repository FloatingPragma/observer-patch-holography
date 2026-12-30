"""Use the real incident crest as a source for forty matched ring assays."""

from copy import deepcopy
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
RING = A["RING"]
ANCHOR = A["ANCHOR"]


def sample(reverse, delay, arm, original, face):
    results = {}

    def on_intake(bank, watched, when):
        anchor = watched[ANCHOR]
        outputs = {}
        for setting in ("pass", "withhold", "restore"):
            cp = deepcopy(bank)
            if setting != "pass":
                assert cp.stock[anchor] >= 2
                cp.stock[anchor] -= 1
                cp.stock[cp.a.sink] += 1
                if setting == "restore":
                    cp.stock[cp.a.sink] -= 1
                    cp.stock[anchor] += 1
            cuts = {u: int(cp.credit[k] + cp.debit[k]) for u, k in watched.items()}
            cp.advance(limit=1, reverse=reverse)
            arrival_pages = {
                u: cp.words(i)[cuts[u] :].tobytes().hex() for u, i in watched.items()
            }
            states = [
                [int(cp.stock[watched[u]]), int(cp.hand[watched[u]])] for u in RING
            ]
            bids = {}
            # The pass arm covers the full conditioned ensemble. Selected doses
            # challenge its source before measurement by withdrawal and rescue.
            doses = range(41) if setting == "pass" else (0, 1, 17, 39, 40)
            for n in doses:
                bids[n] = A["purchase"](cp, watched, RING, watched, RING[0], n, reverse)
            outputs[setting] = dict(arrivals=arrival_pages, state=states, bids=bids)
        results[when] = outputs

    checked = A["campaign"](reverse, delay, arm, original, on_intake)
    assert json.loads(json.dumps(checked)) == face
    return results


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    reference = json.loads(
        gzip.decompress((HERE.parent / "wider.json.gz").read_bytes())
    )
    faces = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    data = {}
    for key, rows in reference.items():
        _, _, ordering, delay = map(int, key.split("/"))
        data[key] = {
            arm: sample(bool(ordering), delay, arm, row, faces[key][arm])
            for arm, row in rows.items()
        }
        print(key, "forty matched native pulses and shutter controls", flush=True)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    out = HERE / "pulses.json.gz"
    if not out.exists() and sys.argv[1:]:
        with out.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
