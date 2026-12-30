"""Replay the ordinary Level 5 count experiment in two legal orders."""

from collections import deque
import ctypes as ct
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import argparse
import subprocess
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
SPEC = run_path(str(HERE / "bounds.py"))
from engine import Settlement, totals  # noqa: E402
from opening import prepare  # noqa: E402

K = SPEC["K"]
STOPS = list(SPEC["receivers"](SPEC["screen"](5)).values())


def distances(a):
    depth = np.full(a.sink + 1, -1, np.int32)
    depth[0] = 0
    queue = deque([0])
    while queue:
        u = queue.popleft()
        for v in a.near[u]:
            if v < a.sink and depth[v] < 0:
                depth[v] = depth[u] + 1
                queue.append(int(v))
    assert np.array_equal(depth >= 0, a.active)
    return depth


def serial(a, hand, size):
    chosen = np.array(STOPS, dtype=np.int32)
    issued = np.zeros(a.near.shape, dtype=np.int64)
    dates = np.zeros((size, 4), dtype=np.uint8)
    lengths = np.zeros(size, dtype=np.int32)
    peak = np.zeros(size, dtype=np.int32)
    depth = distances(a)
    assert len(chosen) == 4
    with tempfile.TemporaryDirectory() as tmp:
        library = Path(tmp) / "flights.so"
        subprocess.run(
            [
                "cc",
                "-std=c11",
                "-Wall",
                "-Wextra",
                "-Werror",
                "-O3",
                "-shared",
                "-fPIC",
                str(HERE / "flights.c"),
                "-o",
                library,
            ],
            check=True,
        )
        pay = ct.CDLL(str(library)).flights
        pay.argtypes = [ct.c_int, ct.c_void_p, ct.c_void_p, ct.c_int] + [
            ct.c_void_p
        ] * 6
        arrays = [chosen, issued, dates, lengths, peak, depth]
        assert all(x.flags.c_contiguous for x in [a.near, hand, *arrays])
        assert (
            pay(
                a.sink,
                a.near.ctypes.data,
                hand.ctypes.data,
                size,
                *(x.ctypes.data for x in arrays),
            )
            == 0
        )
    return issued, dates, lengths, peak


def single(a, hand, path):
    """One armed copy per selected date, with the original three-door schedule."""
    load = a.active.astype(np.int32)
    load[0] += 1
    shot = Settlement(replace(a, stock=load, hand=hand.copy())).advance()
    assert shot.settled and np.array_equal(shot.hand, path["final"])
    assert int(shot.credit.sum()) == path["length"]
    assert list(shot.credit[STOPS]) == path["visits"]
    return {
        str(int(u)): bytes(shot.words(int(u))).hex() for u in np.flatnonzero(shot.debit)
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    record = parser.parse_args().record
    a = prepare(5, seed=87491)
    parent = Settlement(a).advance()
    assert parent.settled and (parent.mask[a.active] == 31).all()
    blank, ready, before = totals(a)
    assert np.array_equal(ready, parent.hand)
    assert np.array_equal(before, parent.sent)
    # Leaving two marks unused projects union onto the three retained marks.
    # The intervention on the source is made only after clearance.
    muted = Settlement(replace(a, mask=a.mask & 7)).advance()
    assert muted.settled and np.array_equal(muted.mask, parent.mask & 7)
    assert np.array_equal(muted.sent, before)
    assert np.array_equal(muted.tape & 7, parent.tape & 7)

    assert np.array_equal(blank[:-1], a.active[:-1].astype(int))
    increased = a.stock.copy()
    increased[0] += K
    finish, expected, after = totals(replace(a, stock=increased))
    assert (finish[:-1] == blank[:-1]).all() and finish[-1] - blank[-1] == K
    hand = ready.copy()
    issues, dates, length, peak = serial(a, hand, K)
    assert np.array_equal(hand, expected) and np.array_equal(issues, after - before)
    assert int(issues.sum()) - K == int(length.sum()) == 265420699
    assert np.array_equal(dates.sum(axis=0), issues[STOPS].sum(axis=1))
    print(
        "Total, mean and first flight receipts", length.sum(), length.mean(), length[0]
    )
    print("Target, total, count of flights, largest visit count")
    for u, counts in zip(STOPS, dates.T, strict=True):
        print(u, sum(map(int, counts)), np.count_nonzero(counts), counts.max())
    hits = np.flatnonzero(dates[:, -1])
    samples = sorted({0, int(hits[0]), int(hits[-1]), int(np.argmax(peak))})
    first = 0
    hand = ready.copy()
    witnesses = {}
    symbols = {}
    prior = np.zeros_like(parent.credit)
    held = [10368, 39936]
    dates_at_cut = {}

    for selected in samples:
        if selected > first:
            earlier, *_ = serial(a, hand, selected - first)
            prior += earlier.sum(axis=1)
            prior[0] -= selected - first
        old = hand.copy()
        here, *_ = serial(a, hand, 1)
        fields = dict(
            final=hand, length=int(length[selected]), visits=dates[selected].tolist()
        )
        witnesses[selected + 1] = single(replace(a, mask=parent.mask), old, fields)
        dates_at_cut[selected + 1] = {
            str(u): int(parent.credit[u] + prior[u]) for u in held
        }
        alternatives = {}
        for bit in (0, 8, 16):
            labels = muted.mask.copy()
            labels[prior > 0] |= bit
            labels[0] |= bit
            reading = single(replace(a, mask=labels), old, fields)
            for u, word in witnesses[selected + 1].items():
                assert bytes.fromhex(reading[u]) == bytes(
                    (x & 7) + 8 * (7 | bit) for x in bytes.fromhex(word)
                )
            alternatives[bit] = reading
        symbols[selected + 1] = alternatives
        prior += here.sum(axis=1)
        prior[0] -= 1
        first = selected + 1
        print(
            "Direct witness",
            selected + 1,
            fields["length"],
            peak[selected],
            fields["visits"],
        )
    packet = dict(
        start=ready.astype("<i4").tobytes().hex(),
        symbols=symbols,
        dates_at_cut=dates_at_cut,
        issues=issues.astype("<i4").tobytes().hex(),
        targets=STOPS,
        visits=dates.tobytes().hex(),
        witnesses=witnesses,
        peak=peak.astype("<u2").tobytes().hex(),
        length=length.astype("<i4").tobytes().hex(),
    )
    blob = gzip.compress(
        json.dumps(packet, sort_keys=True, separators=(",", ":")).encode(), mtime=0
    )
    target = HERE / "flights.json.gz"
    if not record:
        assert gzip.decompress(target.read_bytes()) == gzip.decompress(blob)
    else:
        target.write_bytes(blob)


if __name__ == "__main__":
    assert __debug__
    main()
