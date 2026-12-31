"""Feed 27 by two ordinary payments and compare consecutive payments from 27 to 12."""

from pathlib import Path
from runpy import run_path
import argparse
import gzip
from hashlib import sha256
import json

import numpy as np

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE / "move.py"))
S = M["S"]


def run(bank, aim, buyers, reverse):
    # The unspent slot at 12 keeps journal capacity separate from funding.
    # An all-spent queue would assume the mounted deliveries were never parked.
    b = S["Q"]["reserve"](bank, {12: 4, 46: 2, 69: 2, 44: 2})
    paid, actions = S["turn"](b, ((12, 27), (46, 27), (69, 44), (44, aim)))
    assert np.array_equal(b.stock[:b.a.sink], bank.stock[:b.a.sink])
    cut = b.credit+b.debit
    grants = [S["Q"]["admit"](b, u, 1) for u in buyers]
    assert np.array_equal(cut, b.credit+b.debit)
    credits = [int(b.credit[u]) for u in (12, 27, 207)]
    assert b.remaining[12] == 1
    # Compare with an independent ordinary account rebuilt at the true release.
    account = M["replace"](b.a, stock=b.stock.copy(), hand=b.hand.copy(), mask=b.mask.copy())
    replay = S["A"]["Settlement"](account).advance(reverse=not reverse)
    live = M["clear"](b, reverse)
    assert live == S["Q"]["words"](replay, np.zeros_like(replay.credit))
    return dict(paid=paid, actions=actions, grants=grants, credits=credits, books=live)


def main(record):
    cases = {}
    for bank, reverse in S["openings"]():
        for aim in (27, 69, 67):
            for buyers in ((12,), (12, 46)):
                result = run(bank, aim, buyers, reverse)
                assert cases.setdefault(f"{aim}/{len(buyers)}", result) == result
    homes = {int(k) for row in cases.values() for case in ("paid", "books") for k in row[case]}
    chart = {str(u): [bank.near[u].tolist(), bank.priority[u].tolist()] for u in homes}
    data = dict(cases=cases, chart=chart, sink=bank.a.sink)
    path = HERE / "payer_launch.json.gz"
    if record:
        with path.open("xb") as f:
            raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
            f.write(gzip.compress(raw, mtime=0))
    assert json.loads(gzip.decompress(path.read_bytes())) == data
    print(sha256(path.read_bytes()).hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    main(parser.parse_args().record)
