"""Vary only the order of five grants. Clear the *whole* collar after each."""

import ctypes
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE.parent / "free_release" / "acquire.py"))
D = run_path(str(HERE / "read.py"))
LAB = F["REG"]["RIG"]["LAB"]
N, W, P, Z = F["CREW"]


def trial(mount, offsets, word):
    _, ids = F["mesh"](*mount)
    a = F["opening"](*mount, offsets, load=(1, 1, 1, 1))
    b = F["Settlement"](a).advance()
    assert not (b.credit.any() or b.debit.any() or b.page.any() or b.known.any())
    # Allocate ample tape for every register including the exterior.
    b = LAB["DRV"]["fork"](b)
    lab = LAB["Lab"](b, ids)
    checks, gateway = [], None
    for grant in word:
        lab.funds({"N": N, "P": P}[grant], 1)
        b.progress[1] = 0  # reactivate quiet service, preserve the next lane
        while not b.settled:
            assert (
                lab.engine.advance(
                    ctypes.byref(lab.view),
                    a.sink,
                    a.bea,
                    b.front.shape[1],
                    mount[1] < 0,
                    1,
                )
                == 0
            )
            if gateway is None and b.credit[a.bea]:
                assert b.credit[a.bea] == 1
                gateway = int(b.first[1]) - 1
        assert b.stock.max() <= 1
        checks.append([int(b.credit[i]) for i in (0, a.bea)])
    # An independent all-at-once count audit. No timing equivalence assumed.
    total = F["Settlement"](F["opening"](*mount, offsets, load=(3, 1, 4, 1)))
    for actual, expected in zip((b.stock, b.hand, b.sent), total.expected, strict=True):
        assert np.array_equal(actual, expected)
    assert b.stock.sum() == 9 and b.stock[-1] == 0
    assert all(b.stock[ids[u]] == 1 for u in F["CREW"])
    chart = {}
    books, marks, _ = F["capture"](b, chart)
    journal = list(b.journal(a.bea))
    assert journal[1]["latestForeignCredit"] == marks[0]
    return chart, dict(books=books, marks=marks, first=gateway, counts=checks)


def run(mount):
    chart, data = {}, {}
    for label, offsets in D["START"].items():
        data[label] = {}
        for word in D["ORDERS"]:
            local, row = trial(mount, offsets, word)
            for u, contacts in local.items():
                assert chart.setdefault(u, contacts) == contacts
            data[label][word] = row
    print(mount, len(data) * len(D["ORDERS"]), "complete releases", flush=True)
    return dict(chart=chart, runs=data)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit(
            "Enable assertions. Use --record only to create a new archive."
        )
    left, right = (run(mount) for mount in F["MOUNTS"])
    assert left == right
    D["audit"](left)
    raw = json.dumps(left, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "records.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
