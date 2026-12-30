"""Promote the opposite receiver on a disposable copy of the same pulse intake."""

import gzip
import json
from pathlib import Path
from runpy import run_path
from copy import deepcopy
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
RING = A["RING"]
OPPOSITE = 62810


def sample(rev, delay, arm, original, face):
    panels = {}

    def at(bank, watched, when):
        cp = deepcopy(bank)
        cp.advance(limit=1, reverse=rev)
        ids = dict(watched)
        for i in cp.near[ids[OPPOSITE]]:
            u = 2 * int(cp.a.names[i // 2]) + int(i % 2)
            ids[u] = int(i)
        workers = (*RING, OPPOSITE)
        chart = {
            u: [
                [2 * int(cp.a.names[i // 2]) + int(i % 2) for i in array[k]]
                for array in (cp.near, cp.priority)
            ]
            for u, k in ids.items()
        }
        assert chart[OPPOSITE][0].count(RING[3]) == 1
        start = [[int(cp.stock[ids[u]]), int(cp.hand[ids[u]])] for u in workers]
        state = face["meters"][when]
        assert start[:6] == list(
            map(list, zip(state["stocks"], state["hands"], strict=True))
        )
        nrange = (
            range(52) if when == "crest" and arm in ("both", "blank") else (0, 1, 51)
        )
        bids = {
            n: A["purchase"](cp, ids, workers, ids, RING[0], n, rev) for n in nrange
        }
        panels[when] = dict(chart=chart, state=start, bids=bids)

    prior = A["campaign"](rev, delay, arm, original, at)
    assert json.loads(json.dumps(prior)) == face
    return panels


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    ref = json.loads(gzip.decompress((HERE.parent / "wider.json.gz").read_bytes()))
    faces = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    data = {}
    for key, arms in ref.items():
        _, _, r, d = map(int, key.split("/"))
        data[key] = {
            a: sample(bool(r), d, a, old, faces[key][a]) for a, old in arms.items()
        }
        print(key, "opposite collector promoted", flush=True)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    dst = HERE / "boundary.json.gz"
    if not dst.exists() and sys.argv[1:]:
        with dst.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dst.read_bytes()) == raw
