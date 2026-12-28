"""Run the same release and witnessed task after two captures, a replacement and a blank."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from engine import Settlement  # noqa: E402
from continuation import reserve, advance_reserved  # noqa: E402
from opening import prepare  # noqa: E402


def pay(parent, grant):
    old = parent.debit + parent.credit
    dose = {} if grant is None else {grant: 1}
    bank = reserve(parent, dose)
    advance_reserved(bank, dose)
    assert bank.settled and (bank.stock[:38] <= 1).all()
    words = [bank.words(u)[int(old[u]) :].tobytes().hex() for u in range(38)]
    return bank, words


def run(reverse):
    a = prepare(0, seed=6254, placement=1, stock=1, reverse_priority=reverse)
    assert sum(a.active) == 38 and all(a.active[:38])
    doors = [[38 if v == a.sink else int(v) for v in row] for row in a.near[:38]]
    pri = a.priority[:38].tolist()
    stock = np.zeros_like(a.stock)
    stock[2] = stock[8] = 1
    cases = {}
    for witness in (33, 23):
        hand = a.hand.copy()
        for u, v in ((2, 7), (8, 7), (7, 20), (20, witness)):
            hand[u] = doors[u].index(v)
        series = {}
        for key, donor in (
            ("blank", None),
            ("positive", 8),
            ("negative", 2),
            ("replacement", 7),
            ("marked", 8),
        ):
            mask = a.mask.copy()
            if key == "marked":
                assert mask[8] == 0
                mask[8] |= 1
            b = Settlement(replace(a, stock=stock, hand=hand, mask=mask)).advance()
            assert not (b.credit + b.debit).any()
            stages = {}
            for name, g in (("capture", donor), ("release", 7), ("task", 20)):
                b, stages[name] = pay(b, g)
            probes = {}
            for u in (2, 8):
                _, probes[str(u)] = pay(b, u)
            series[key] = dict(stages=stages, sourceProbes=probes)
            if key == "blank":
                _, series[key]["secondTaskGrant"] = pay(b, 20)
        cases[str(witness)] = dict(hands=hand[:38].tolist(), trials=series)
    return dict(
        doors=doors, priority=pri, initialLabels=a.mask[:38].tolist(), cases=cases
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    data = {k: run(v) for k, v in (("standard", False), ("reversed", True))}
    raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "books.json.gz"
    if args.record:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("20 captures and 40 independent post-release source challenges.")
