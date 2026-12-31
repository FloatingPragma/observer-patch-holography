"""Intervene on one working balance pair, then run ordinary unmodified service."""

import argparse
from dataclasses import replace
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "source_race.py"))


def clear(bank, reverse):
    expected = S["A"]["Settlement"](replace(bank.a, stock=bank.stock.copy(),
                                            hand=bank.hand.copy(), mask=bank.mask.copy())).expected
    start, sent = bank.credit + bank.debit, bank.sent.copy()
    bank.advance(reverse=reverse)
    assert bank.settled
    for actual, predicted in zip((bank.stock, bank.hand, bank.sent-sent), expected, strict=True):
        assert np.array_equal(actual, predicted)
    return S["Q"]["words"](bank, start)


def prepare(bank, origin, dest, dose, reverse):
    # The dest reservation buys journal capacity only. The apparatus moves
    # one unit without adding or removing anything from the bank.
    b = S["Q"]["reserve"](bank, {dest: 1, 27: dose})
    before = b.credit + b.debit
    assert origin != dest and b.stock[origin] == b.stock[dest] == 1
    b.stock[origin] -= 1
    b.stock[dest] += 1
    b.progress[1] = 0
    setup = clear(b, reverse)
    equal = np.array_equal(b.stock, bank.stock)
    return b, dict(move=[[origin, int(before[origin]), -1], [dest, int(before[dest]), 1]],
                   setup=setup, restored=equal)


def release(b, row, dose, reverse):
    sale = S["Q"]["admit"](b, 27, dose)
    marks = [int(b.credit[u]) for u in (27, 12, 5, 207)]
    live = clear(b, reverse)
    assert b.remaining == {row["move"][1][0]: 1}
    return dict(row, sale=sale, credits=marks, books=live)


def run(bank, dest, dose, reverse):
    return release(*prepare(bank, 31, dest, dose, reverse), dose, reverse)


def main(record):
    data = {}
    for bank, reverse in S["openings"]():
        for dest in (44, 69, 98):
            for dose in (1, 2):
                key = f"{dest}/{dose}"
                row = run(bank, dest, dose, reverse)
                assert data.setdefault(key, row) == row
    addresses = {u for row in data.values() for part in ("setup", "books") for u in row[part]}
    chart = {u: [bank.near[int(u)].tolist(), bank.priority[int(u)].tolist()] for u in addresses}
    receipt = dict(cases=data, chart=chart, sink=bank.a.sink)
    path = HERE / "move.json.gz"
    if record:
        with path.open("xb") as writer:
            text = json.dumps(receipt, sort_keys=True, separators=(",", ":"))
            writer.write(gzip.compress(text.encode(), mtime=0))
    assert json.loads(gzip.decompress(path.read_bytes())) == receipt
    print(sha256(path.read_bytes()).hexdigest())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main(parser.parse_args().record)
