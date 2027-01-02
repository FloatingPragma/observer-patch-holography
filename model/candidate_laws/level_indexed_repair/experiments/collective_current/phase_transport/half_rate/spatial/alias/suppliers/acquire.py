"""Run fixed purchases on separate native copies of the same ordinary stop."""

import ctypes
from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
A = run_path(str(R["SOURCE"].with_name("acquire.py")))
K = A["PRICE"]["K"]


def purchase(parent, nodes, order):
    bank = K["fork"](parent)
    view = K["View"](*(getattr(bank, k).ctypes.data for k in K["FIELDS"]))

    def act(*ops):
        arr = np.asarray(ops, dtype=np.int32)
        return K["native"]().mounted(
            ctypes.byref(view),
            bank.a.sink,
            bank.a.bea,
            bank.front.shape[1],
            arr.ctypes.data,
            len(arr),
        )

    start = bank.credit + bank.debit
    bids = []
    for w in order:
        i = nodes[w]
        code = act(i)
        assert code in (0, 8)
        bids.append(int(code))
        if code:
            assert act(-i - 1, 1) == 0 and act(i) == 0
    edits = {
        int(2 * bank.a.names[i // 2] + i % 2): bank.words(i)[start[i] :].tobytes().hex()
        for i in np.flatnonzero(bank.credit + bank.debit != start)
    }
    return bids, edits


def run():
    archive = R["load"]()
    _, _, circuits, chart, sites = A["LAB"]["layout"](202)
    table = A["SP"]["RIG"]["TABLE"]
    keys = sorted(chart)
    rows = []
    extensions = []
    for reverse in (0, 1):
        for choices in product("fo", repeat=3):
            label = "".join(choices)
            bank, nodes, early = A["prepare"](
                202, reverse, chart, sites, circuits, label, table
            )
            old, pages, _ = archive[f"202/{reverse}"][label]
            assert old == early
            starts = bank.credit + bank.debit
            initial = [
                [int(bank.stock[nodes[w]]), int(bank.hand[nodes[w]])]
                for w in R["WORKERS"]
            ]

            def page(w):
                i = nodes[w]
                return bank.words(i)[starts[i] :].tobytes()

            marks = []
            for k in range(1, 7):
                while sum(x % 8 == 5 for x in page(65180)) < k:
                    assert not bank.settled
                    bank.advance(limit=1, reverse=reverse)
                lengths = [len(page(w)) for w in keys]
                assert all(
                    bytes.fromhex(pages[str(w)]).startswith(page(w)) for w in keys
                )
                marks.append(
                    [lengths, [purchase(bank, nodes, order) for order in R["ORDERS"]]]
                )
                extensions.append(purchase(bank, nodes, R["EXTENDED"]))
            bank.advance(reverse=reverse)
            assert bank.settled and all(page(w).hex() == pages[str(w)] for w in keys)
            rows.append([reverse, label, initial, marks])
        print("Completed scan", reverse, flush=True)
    return [
        json.dumps(v, separators=(",", ":"), sort_keys=True).encode()
        for v in ([keys, rows], extensions)
    ]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record-extension"]):
        raise SystemExit("Enable assertions. Use --record-extension only once.")
    for path, data in zip((R["FILE"], R["EXTRA"]), run(), strict=True):
        if sys.argv[1:] and path == R["EXTRA"]:
            with path.open("xb") as target:
                target.write(compress(data, mtime=0))
        assert decompress(path.read_bytes()) == data
        print(path.name, sha256(data).hexdigest())
