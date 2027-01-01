"""Two equal-budget questions after identical serial probes at observer 0."""

from collections import Counter
from gzip import compress, decompress
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "probe.py"))
Q, P, AUDIT = S["Q"], S["P"], S["AUDIT"]
JOBS = ((7, 1), (5, 3))


def batch(near, order, lanes, h, n):
    stock = [0] * 23
    stock[0] = n
    hand = list(h)
    w = bytearray()
    lane = 0
    while any(stock[:22]):
        incoming = []
        for i in range(22):
            if lanes[i] != lane:
                continue
            for _ in range(min(3, stock[i])):
                d = hand[i]
                j = near[i][d]
                stock[i] -= 1
                hand[i] = (d + 1) % 3
                if i == 0:
                    w.append(d)
                if j == 0:
                    incoming.append(3 + order.index(i))
                stock[j] += 1
        w.extend(sorted(incoming))
        lane = 1 - lane
    return bytes(w), tuple(hand)


def forecast():
    # The opening and cyclic doors are common across intake priorities.
    # Use only 0's original prefix for the fit, then change the intake order.
    row = Q["read"]("challenge.json.gz")
    chart, feeder = Q["visible"](row, Q["read"]("forecast.json"))
    lanes = [u % 2 for u in chart["ids"]]
    near, priority = P["chart"](chart)
    info = P["calculate"](chart)
    assert info["through_entry"] == 1422
    expected = {}
    for k in "AC":
        funding = {21: P["DEPOSIT"], **Counter(P["OFFERS"][k]), 0: 14}
        # Both grants at the remote stations and all fourteen local
        # probes have cleared. Their total is all the final turns need.
        hands = {
            P["drain"](near, (*h, feeder), funding)[1] for h in P["possibilities"](info)
        }
        for rev in (False, True):
            order = priority[::-1] if rev else priority
            for i, (a, b) in enumerate(JOBS):
                options = set()
                for h in hands:
                    first, t = batch(near, order, lanes, h, a)
                    second, end = batch(near, order, lanes, t, b)
                    assert end == P["drain"](near, h, {0: 8})[1]
                    options.add((first, second))
                assert len(options) == 1
                expected[rev, k, i] = options.pop()
    return expected


def acquire():
    a = run_path(str(HERE / "acquire.py"))

    def run(rev, k, reverse):
        ids, source = a["setup"](202, rev, 1478)
        parent, dates = a["release"](source, ids, a["PULSES"][k], reverse)

        def ask(bank, n):
            at = [len(bank.words(u)) for u in ids]
            a["advance_reserved"](bank, {0: n}, reverse=reverse)
            assert bank.settled
            return [
                bank.words(u)[j:].tobytes().hex() for u, j in zip(ids, at, strict=True)
            ]

        child = a["reserve"](parent, {0: 14})
        steps = [ask(child, 1) for _ in range(14)]
        trials = []
        for job in JOBS:
            copy = a["reserve"](child, {0: 8})
            trials.append([ask(copy, n) for n in job])
        return dict(
            ids=ids,
            near=source.near[ids].tolist(),
            order=source.priority[ids].tolist(),
            first=source.hand[ids].tolist(),
            sink=source.sink,
            words=[parent.words(u).tobytes().hex() for u in ids],
            at=dates,
            steps=steps,
            trials=trials,
        )

    rows = []
    for rev in (False, True):
        for k in "AC":
            row = run(rev, k, False)
            assert row == run(rev, k, True)
            rows.append(row)
    return rows


def readout(rows, expected):
    original = Q["read"]("challenge.json.gz")
    before = json.loads(decompress((HERE / "probe.json.gz").read_bytes()))
    results = {}
    for (rev, k), row in zip(
        ((rev, k) for rev in (False, True) for k in "AC"), rows, strict=True
    ):
        assert all(
            row[key] == original[key] for key in ("ids", "first", "near", "sink")
        )
        assert row["order"][0] == original["order"][0][:: -1 if rev else 1]
        assert row["at"] == original["trials"][k]["at"]
        if not rev:
            assert row["words"] == original["trials"][k]["words"]
            assert row["steps"] == before[k][:14]

        def ledger(h, words, n):
            return AUDIT["ledger"](
                row, h, list(map(bytes.fromhex, words)), {0: n}, {}, {}
            )[0]

        h, _ = AUDIT["ledger"](
            row,
            row["first"],
            list(map(bytes.fromhex, row["words"])),
            {21: 80000},
            Counter(P["OFFERS"][k]),
            row["at"],
        )
        assert len(row["steps"]) == 14
        for w in row["steps"]:
            h = ledger(h, w, 1)
        results[rev, k, -1] = tuple(w[0] for w in row["steps"])
        for i, ((a, b), (first, second)) in enumerate(
            zip(JOBS, row["trials"], strict=True)
        ):
            end = ledger(ledger(h, first, a), second, b)
            assert end == P["drain"](P["chart"](row)[0], h, {0: 8})[1]
            pair = bytes.fromhex(first[0]), bytes.fromhex(second[0])
            assert pair == expected[rev, k, i]
            combined = b"".join(pair)
            assert [combined.count(j) for j in range(6)] == [5, 4, 5, 2, 2, 2]
            results[rev, k, i] = pair
            print(rev, k, (a, b), *["".join(map(str, w)) for w in pair])
    for rev in (False, True):
        for i in (-1, 0):
            assert results[rev, "A", i] == results[rev, "C", i]
        x, y = [results[rev, k, 1] for k in "AC"]
        assert x[0] == y[0]
        u, v = map(b"".join, (x, y))
        assert u[:14] == v[:14]
        assert u[15] == 1 and v[15] >= 3
        assert rows[2 * rev + 1]["order"][0][v[15] - 3] == (3 if rev else 7)
    return results


def check(run=False, write=False):
    expected = forecast()
    path = HERE / "questions.json.gz"
    if run:
        data = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
        if write:
            with path.open("xb") as f:
                f.write(compress(data, mtime=0))
        assert data == decompress(path.read_bytes())
    return readout(json.loads(decompress(path.read_bytes())), expected)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"], ["--record"]):
        raise SystemExit(
            "Enable assertions. --native checks both traversals. --record creates once."
        )
    check(bool(sys.argv[1:]), sys.argv[1:] == ["--record"])
