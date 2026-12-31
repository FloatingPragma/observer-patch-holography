"""Acquire the calibrated peer brackets on the reference service."""

from hashlib import sha256
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "source_race.py"))
Q = S["Q"]
TRIGGERS = {"early": (0, 7), "late": (5, 12)}


def wait_for(b, start, pair, reverse):
    payer, home = pair
    receipt = 3 + b.priority[home].tolist().index(payer)
    while receipt not in b.words(home)[start[home]:]:
        assert not b.settled
        b.advance(limit=1, reverse=reverse)
    return Q["words"](b, start)


def run(bank, aim, when, reverse):
    # As in payer_launch, reserve unused space for the parked deliveries.
    b = Q["reserve"](bank, {12: 4, 46: 2, 69: 2, 44: 2, 16: 3})
    paid, actions = S["turn"](b, ((12, 27), (46, 27), (69, 44), (44, aim)))
    assert np.array_equal(b.stock[:b.a.sink], bank.stock[:b.a.sink])
    cut = b.credit + b.debit
    grants = [Q["admit"](b, u, 1) for u in (12, 46)]
    prefix = wait_for(b, cut, TRIGGERS[when], reverse) if when in TRIGGERS else {}
    if when != "off":
        grants.append(Q["admit"](b, 16, 3))
    b.advance(reverse=reverse)
    assert b.settled and max(b.stock[:b.a.sink]) <= 1
    return dict(paid=paid, actions=actions, grants=grants, prefix=prefix, books=Q["words"](b, cut))


def acquire():
    cases = {}
    for bank, reverse in S["openings"]():
        for aim in (27, 69, 67):
            for when in ("off", "opening", "early", "late"):
                case = run(bank, aim, when, reverse)
                assert cases.setdefault(f"{aim}/{when}", case) == case
    seen = {u for row in cases.values() for k in ("paid", "books") for u in row[k]}
    chart = {u: [bank.near[int(u)].tolist(), bank.priority[int(u)].tolist()] for u in seen}
    return dict(cases=cases, chart=chart, sink=bank.a.sink)


def pulses():
    collect = run_path(str(HERE / "payer_pulses.py"))["collect"]
    return collect((7, 16, 18, 0, 29, 33, 52, 54))


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["pulses"], ["pulses", "--record"]):
        raise SystemExit("Enable assertions. Optional arguments are pulses and --record.")
    calibration = "pulses" in sys.argv
    data = pulses() if calibration else acquire()
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / ("peer_unit.json.gz" if calibration else "peer_span.json.gz")
    if "--record" in sys.argv:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Both service orders agree.", sha256(path.read_bytes()).hexdigest())
