"""Compare repeated source grants with a three-way funding control on 18 guides."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
local = run_path(str(HERE.parent / "light/direct.py"))
lab, P, D, Y = (local[k] for k in ("trial", "P", "sender", "Y"))


def run(width):
    base, ids, _ = lab["lab"]["apparatus"](width, 0, Y)
    names = {v: str(u) for u, v in ids.items()}
    roster, rows = {}, []

    def batch(parent, grants):
        """Keep the first lane visit separate, including an empty visit."""
        batch = [ids[u] for u in grants]
        bank = P.reserve(parent, batch)
        words = []
        for limit in (1, -1):
            start = bank.credit + bank.debit
            if limit == 1:
                P.advance_reserved(bank, batch, limit=1)
            else:
                bank.advance()
            words.append(
                {
                    names[i]: bank.words(i)[int(start[i]) :].tobytes().hex()
                    for i in np.flatnonzero(start != bank.credit + bank.debit)
                }
            )
        assert bank.settled and bank.stock.max() <= 1
        return bank, [list(grants), *words]

    for key in local["trios"]:
        h, stock = base.hand.copy(), base.stock.copy()
        stock[ids[D]] = 1
        h[ids[D]] = P.chart(D).index(Y)
        h[ids[Y]] = P.chart(Y).index(lab["IN"])
        for u, side in key:
            h[ids[u]] = side
        cold = P.Settlement(replace(base.a, hand=h, stock=stock)).advance()
        sites = sorted([D, Y, *(u for u, _ in key)])

        def assay(bank):
            paid = lab["prices"](bank, ids, sites, roster, through_cost=True)
            _, probe = lab["payment"](bank, ids, D)
            return [paid, probe]

        trials = {}
        for source in lab["SOURCES"]:
            bank = cold
            serial, controls = [], []
            for _ in range(3):
                bank, entries = lab["payment"](bank, ids, source)
                serial.append([entries, assay(bank)])
            for grants in ([source] * 3, P.chart(source)):
                other, segments = batch(cold, grants)
                assert np.array_equal(bank.stock, other.stock)
                assert np.array_equal(bank.hand, other.hand)
                controls.append([segments, assay(other)])
            trials[str(source)] = [serial, controls]
        rows.append([assay(cold), trials])
    return dict(roster=roster, rows=rows)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = run(4)
    assert data == run(7)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("288 price and probe comparisons match at widths four and seven.")
