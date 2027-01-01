"""Register 0 with 83 or 61, leaving all hands, contacts and receipts unchanged."""

from dataclasses import replace
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "check.py"))
SOURCE = run_path(str(BASE["STREAM"] / "acquire.py"))


def measure(row, reverse):
    ids = row["ids"]
    peer = ids[9]
    sink = row["sink"]
    a = SOURCE["prepare"](
        row["level"], seed=1477, reverse_priority=row["reverse_priority"]
    )
    assert a.active[ids].all() and a.hand[ids].tolist() == row["first"]
    assert peer == {2: 83, 202: 61}[row["level"]]
    active = np.zeros(sink + 1, dtype=bool)
    active[ids] = True
    stock = active.astype(np.int32)
    stock[7] += 1_760_000
    near = np.full((sink + 1, 3), sink, dtype=np.int32)
    priority = np.full_like(near, -1)
    for u in ids:
        near[u] = [v if v in ids else sink for v in a.near[u]]
        peers = [v for v in a.priority[u] if v in ids]
        priority[u, : len(peers)] = peers
    assert near[ids].tolist() == row["near"] and priority[ids].tolist() == row["order"]
    opening = replace(
        a,
        names=a.names[: sink // 2],
        sink=sink,
        near=near,
        priority=priority,
        active=active,
        hand=a.hand[: sink + 1].copy(),
        stock=stock,
        sources=[7],
        mask=np.zeros_like(stock, dtype=np.uint8),
        bea=peer,
    )
    release = SOURCE["Settlement"](opening).advance(reverse=reverse)
    assert release.settled and release.stock[sink] == 1_760_000
    for i, u in enumerate(ids):
        assert release.words(u).tobytes() == bytes.fromhex(row["words"][i])
    return [
        release.front[k, : release.credit[u]].astype("<u4").tobytes()
        for k, u in enumerate([0, peer])
    ]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    raw = decompress((HERE.parent / "long.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == BASE["LONG"]
    records = []
    for row in json.loads(raw):
        fronts = measure(row, False)
        assert fronts == measure(row, True)
        record = [sha256(b).hexdigest() for b in fronts]
        print(
            row["level"],
            row["reverse_priority"],
            row["ids"][9],
            [len(b) // 4 for b in fronts],
            record,
            flush=True,
        )
        records.append(record)
    if sys.argv[1:] == ["--record"]:
        with (HERE / "marks.json").open("x") as f:
            f.write(json.dumps(records, indent=2) + "\n")
    assert records == json.loads((HERE / "marks.json").read_bytes())
