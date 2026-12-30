"""Fork the settled two-capture bank and ask both questions by ordinary service."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import acquire
import page_chart as chart
from continuation import advance_reserved, reserve
from engine import PAIRS, Settlement

PAIRS_BY_INDEX = [str(2**i + 2**j) for i, j in PAIRS]


def cut(bank, addresses, previous):
    """Export all new words and the pages retained by their authors at clearance."""
    assert bank.settled and bank.stock[bank.a.sink] == 0
    lengths = bank.credit + bank.debit
    records = {}
    for i in np.flatnonzero(lengths > previous):
        book = bank.words(i)[int(previous[i]):].tobytes().hex()
        pages = {}
        for k in np.flatnonzero(bank.page[i]):
            date, author = divmod(int(bank.page[i, k]), 1 << 32)
            pages[PAIRS_BY_INDEX[k]] = [addresses[author-1], date]
        records[str(addresses[i])] = [book, pages]
    return records, lengths


def collect(level, width=1):
    n, gate, turn = chart.I["ANCHORS"][level]

    def install(_, near):
        return chart.mount(n, near, gate, turn)

    mesh, labels, loc, roster, reverse = acquire.prepare_chart(level, width, install)
    addresses = {loc(u): u for u in labels.values()}
    cases = {}
    for key, args in chart.choices():
        stations, hands, tags, donors, _ = chart.apparatus(n, labels, *args)
        sites = {k: loc(v) for k, v in stations.items()}
        stock = mesh.stock.copy()
        stock[[sites[k] for k in "TWZXY"]] = 0
        stock[[loc(u) for u in donors]] += 1
        hand = np.zeros_like(mesh.hand)
        mask = np.zeros_like(mesh.mask)
        for u, v in hands.items():
            hand[loc(u)] = roster[str(u)].index(v)
        for u, bit in tags.items():
            mask[loc(u)] = bit
        cases[key] = []
        for priority in (mesh.priority, reverse):
            opening = replace(mesh, stock=stock, hand=hand, mask=mask, priority=priority)
            parent = Settlement(opening).advance()
            capture, start = cut(parent, addresses, np.zeros_like(parent.credit))
            trial = {"capture": capture}
            for question in "WF":
                grants = [sites[k] for k in question + "ZZ"]
                bank = reserve(parent, grants)
                before = start
                trial[question] = []
                for u in grants:
                    advance_reserved(bank, [u])
                    records, before = cut(bank, addresses, before)
                    trial[question].append(records)
                assert not bank.remaining
            cases[key].append(trial)
    return dict(roster=roster, cases=cases)


def run(record):
    data = {str(level): collect(level) for level in chart.I["ANCHORS"]}
    assert data["202"] == collect(202, 2)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "pages.json.gz"
    if record:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Both questions match every book and page at all levels and both collar widths.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    run(bool(sys.argv[1:]))
