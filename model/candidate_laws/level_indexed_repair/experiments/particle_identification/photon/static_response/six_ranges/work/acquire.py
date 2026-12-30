"""Buy ranges before emission on the three registered static-source mounts."""
from dataclasses import replace
from pathlib import Path
import gzip
import json
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
STATIC = HERE.parents[1]
SETUP = runpy.run_path(str(STATIC / "small.py"))
API, SMALL = SETUP["API"], SETUP["SMALL"]
S = API["S"]
DOSES = (24, 48, 96, 192)


def acquire(level, *, width=None):
    assert (level == 1 and width is None) or (level == 202 and width > 0)
    name = "small" if level == 1 else "books"
    original = json.loads(gzip.decompress((STATIC / f"{name}.json.gz").read_bytes()))
    sites = original["sites"][:12]
    if level == 1:
        mesh = SMALL["prepare"](1, placement=1, stock=1)
        ids = {u: u for u in sites}
    else:
        mesh, ids, _ = API["LAB"]["apparatus"](width)
    local = [ids[u] for u in sites]
    hands = np.zeros_like(mesh.hand)
    hands[local] = original["initial"]
    raw = {}
    for mount, rims in API["MOUNTS"].items():
        stocked = local[:6] + [local[6 + i] for i in rims]
        for n in (0, *DOSES):
            for j in range(6 if n else 1):
                stock = np.zeros_like(mesh.stock)
                stock[stocked] = 1
                stock[local[j]] += n
                opening = replace(mesh, stock=stock, hand=hands, mask=np.zeros_like(mesh.mask))
                bank = S.Settlement(opening).advance()
                assert bank.settled
                if level == 202:
                    for u in np.flatnonzero(bank.debit):
                        for side in np.flatnonzero(bank.sent[u]):
                            if mesh.near[u, side] == mesh.sink:
                                station = 2 * mesh.names[u // 2] + u % 2
                                assert S.drain(S.chart(station)[side] // 2), "enlarge collar"
                raw[f"{mount}/{n}/{j}"] = {
                    "books": [bank.words(u).tobytes().hex() for u in local],
                    "sink": int(bank.stock[mesh.sink]),
                }
                if not n:
                    assert not bank.tape.size and not bank.stock[mesh.sink]
    return raw


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    results = {"1": acquire(1), "202": acquire(202, width=18)}
    assert results["202"] == acquire(202, width=24)
    data = json.dumps(results, separators=(",", ":"), sort_keys=True).encode()
    archive = HERE / "books.json.gz"
    if sys.argv[1:] and not archive.exists():
        with archive.open("xb") as stream:
            stream.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == data
    print("Verified three blank comparisons and 72 funded surveys per level, including two Level 202 collars.")


if __name__ == "__main__":
    main()
