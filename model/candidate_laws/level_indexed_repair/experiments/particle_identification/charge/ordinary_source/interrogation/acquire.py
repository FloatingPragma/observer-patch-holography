"""Read subsequent local purchases on copies of the same Level 5 clearance."""

from collections import Counter
import ctypes
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[4]
sys.path.insert(0, str(LAW))
from engine import FIELDS, Settlement, View, native, totals  # noqa: E402
from opening import prepare  # noqa: E402

LAB = run_path(str(HERE.parent / "far_flight.py"))["LAB"]
DONORS = {"blank": None, "original": 0, "same": 10, "opposite": 4, "zero": 2}
QUESTIONS = {101: 10, 124: 9, 2330: 322}


def issue_path(hands, start, neighbours):
    """Forecast the unique legal payer at each step of a single-grant shot."""
    payers = []
    u = start
    sink = len(neighbours) - 1
    while u != sink:
        payers.append(u)
        k = hands[u]
        hands[u] = (k + 1) % 3
        u = neighbours[u][k]
    return payers


def series(a, recipient, admissions, keep):
    budget = a.stock.copy()
    for u, count in Counter(admissions).items():
        budget[u] += count
    b = Settlement(replace(a, stock=budget))
    b.stock[:] = a.stock
    view = View(*(getattr(b, key).ctypes.data for key in FIELDS))
    hands = a.hand.tolist()
    peers = a.near.tolist()
    answers, held = [], {}
    for shot, source in enumerate(admissions):
        path = issue_path(hands, source, peers)
        actions = np.array([-source - 1, 1, *path], dtype=np.int32)
        before = b.credit + b.debit
        result = native().mounted(
            ctypes.byref(view),
            a.sink,
            a.bea,
            b.front.shape[1],
            actions.ctypes.data,
            len(actions),
        )
        assert result == 0
        # With a single excess any legal paying sequence must be the ordinary
        # flight. A true collector is the only site that can end this shot.
        assert b.stock[a.sink] == a.stock[a.sink] + shot + 1
        stop = b.credit + b.debit
        answers.append(b.words(recipient)[before[recipient] :].tobytes().hex())
        if shot in keep:
            held[str(shot)] = {
                str(u): b.words(u)[before[u] :].tobytes().hex()
                for u in np.flatnonzero(stop != before)
            }
            if keep[shot]:
                initial_hand = np.asarray(hands, dtype=np.int32)
                for u, count in Counter(path).items():
                    initial_hand[u] = (int(initial_hand[u]) - count) % 3
                load = a.stock.copy()
                load[source] += 1
                ordinary = Settlement(
                    replace(a, hand=initial_hand, stock=load)
                ).advance()
                assert ordinary.settled and np.array_equal(ordinary.hand, b.hand)
                assert held[str(shot)] == {
                    str(u): ordinary.words(u).tobytes().hex()
                    for u in np.flatnonzero(ordinary.credit + ordinary.debit)
                }
    assert np.array_equal(b.stock, b.expected[0]) and np.array_equal(
        b.sent, b.expected[2]
    )
    assert np.array_equal(b.hand, b.expected[1])
    return answers, held


def acquisition():
    a = prepare(5, seed=87491, placement=1, stock=4)
    packet = json.loads(gzip.decompress((LAB["HERE"] / "flights.json.gz").read_bytes()))
    stock, ready, paid = totals(a)
    assert int(paid.sum()) == 83561081
    assert np.array_equal(ready, LAB["unpack"](packet, "start", "<i"))
    assert np.array_equal(stock[:-1], a.active[:-1].astype(int))
    # All working masks are 31 at the published clearance. These replay
    # openings reproduce the post-cut compact issue and receipt words; initial
    # report pages and absolute ordinal counters are outside this measurement.
    a = replace(a, hand=ready, stock=stock, mask=a.active.astype(np.uint8) * 31)
    result = {}
    for receiver, size in QUESTIONS.items():
        trains = {}
        for name, donor in DONORS.items():
            prefix = [] if donor is None else [donor]
            seq = prefix + [receiver] * size
            keep = {}
            if receiver == 2330 and donor in (0, 4):
                keep = {len(prefix) + k - 1: k == 321 for k in (29, 321)}
            answers, held = series(a, receiver, seq, keep)
            trials = {
                "source_word": answers[0] if prefix else "",
                "answers": answers[len(prefix) :],
                "held": held,
            }
            if receiver == 2330 and donor is not None:
                trials["reverse"] = {
                    str(k): series(a, receiver, [receiver] * k + [donor], {})[0][-1]
                    for k in (320, 321)
                }
            trains[name] = trials
        result[str(receiver)] = trains
    return result


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    raw = json.dumps(acquisition(), separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as dest:
            dest.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
