"""Two independent native clock placements and all directed work differences."""

import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from outside import read_pair  # noqa: E402
from acquire import change, mount, Settlement  # noqa: E402
import numpy as np  # noqa: E402


def measure(row):
    front = {}
    for arm in row["arms"]:
        books = []
        for pos, index in (((11, 3), 0), ((4, 6), 1)):
            pair = read_pair(row, arm, False, pos)
            assert pair == read_pair(row, arm, True, pos)
            books.append(pair[index][:32])
        front[arm] = books
    return front


def total(row, arm, extra):
    a, path, _, _ = mount(
        row["level"], row["sites"][0], row["phase"], row["reverse"]
    )
    change(a, path, arm)
    a.stock[path[3]] += extra
    b = Settlement(a).advance()
    assert b.settled
    # Match the entire aggregate directed ledger to the paid local books,
    # including collector issues. The kernel checks an independent legal queue.
    for site in np.flatnonzero(a.active):
        code = b.words(site).tobytes()
        for d, v in enumerate(a.near[site]):
            count = code.count(d)
            assert count == b.sent[site, d]
            if v != a.sink:
                slot = a.priority[v].tolist().index(site)
                assert count == b.words(v).tobytes().count(3 + slot)
    return b


def differences(row, extra):
    original = total(row, "blank", extra)
    ledger = {}
    for arm in ("forward", "backward", "both"):
        bank = total(row, arm, extra)
        assert np.array_equal(bank.stock, original.stock)
        assert np.array_equal(bank.hand, original.hand)
        delta = bank.sent - original.sent
        ledger[arm] = [
            [int(u), int(bank.near[u, d]), int(delta[u, d])]
            for u, d in zip(*np.nonzero(delta), strict=True)
        ]
    return dict(loss=int(original.stock[-1]), changes=ledger)


def capture(row):
    reports = measure(row)
    ledger = [differences(row, n) for n in (0, 1)]
    print(row["level"], row["phase"], row["reverse"], flush=True)
    return dict(reports=reports, ledger=ledger)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    rows = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    data = [capture(row) for row in rows]
    file = HERE / "sign.json.gz"
    if sys.argv[1:] == ["--write"]:
        file.write_bytes(gzip.compress(json.dumps(data).encode(), mtime=0))
    else:
        assert data == json.loads(gzip.decompress(file.read_bytes()))
        print("The external clocks and directed balances match.")
