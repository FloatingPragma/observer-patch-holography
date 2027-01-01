"""Eleven working stations. No calls, purchases or changes after the opening."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ARMS = run_path(str(HERE.parent / "acquire.py"))


def acquire(level, side, extension, reverse):
    a, ids = ARMS["setup"](level, side, reverse, bias=False)
    mesh = ARMS["prepare"](level, stock=1, reverse_priority=reverse)
    # Give a formerly absorbing exit on C a third station with a return door.
    mid = ids[7]
    k = mesh.near[mid].tolist().index(ids[6])
    leaf = int(mesh.near[mid, (k + extension) % 3])
    assert leaf not in ids and leaf != a.sink
    assert set(mesh.near[leaf]) & set(ids) == {mid}
    ids.append(leaf)
    near, order, hand = a.near.copy(), a.priority.copy(), a.hand.copy()
    active, stock = a.active.copy(), a.stock.copy()
    active[leaf] = True
    stock[leaf] = 1
    hand[leaf] = mesh.near[leaf].tolist().index(mid)
    for u in (leaf, mid):
        near[u] = [v if v in ids else a.sink for v in mesh.near[u]]
        peers = [v for v in mesh.priority[u] if v in ids]
        order[u, : len(peers)] = peers
    app = replace(a, near=near, priority=order, active=active, hand=hand, stock=stock)
    bank = ARMS["Settlement"](app).advance()
    other = ARMS["Settlement"](app).advance(reverse=True)
    assert bank.settled and other.settled
    for field in ("tape", "front", "start", "stock", "sent"):
        assert np.array_equal(getattr(bank, field), getattr(other, field))
    assert bank.stock[a.sink] == 2048 and (bank.stock[ids] == 1).all()
    assert not bank.mask.any()
    return dict(
        level=level,
        side=side,
        extension=extension,
        reverse_priority=reverse,
        names=[app.address(i) for i in ids],
        ids=ids,
        sink=a.sink,
        near=near[ids].tolist(),
        priority=order[ids].tolist(),
        stock=stock[ids].tolist(),
        hand=hand[ids].tolist(),
        words=[bank.words(i).tobytes().hex() for i in ids],
        front=[bank.front[k, : bank.credit[i]].tolist() for k, i in enumerate(ids[:2])],
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes a missing archive.")
    rows = [acquire(*case) for case in product((2, 202), (1, 2), (1, 2), (False, True))]
    raw = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "free.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(len(rows), sha256(raw).hexdigest())
