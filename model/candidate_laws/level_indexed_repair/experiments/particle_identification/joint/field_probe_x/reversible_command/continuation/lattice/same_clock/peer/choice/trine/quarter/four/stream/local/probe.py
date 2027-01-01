"""Reconstruct every answer to a serial one-unit probe from 0's early record."""

from collections import Counter
from gzip import compress, decompress
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
Q = run_path(str(HERE / "check.py"))
P = Q["P"]
AUDIT = Q["AUDIT"]
PROBES = (0,) * 14
OBS = {0: 0, 7: 21}


def predict(public, feeder):
    near, order = P["chart"](public)
    info = P["calculate"](public)

    # Each unit walks until it hits collection. There is no simultaneous
    # second path. 0 can predict its own entries in delivery order.
    def trace(h, start):
        h = list(h)
        i = start
        word = bytearray()
        while i < 22:
            d = h[i]
            j = near[i][d]
            h[i] = (d + 1) % 3
            if i == 0:
                word.append(d)
            if j == 0:
                word.append(3 + order.index(i))
            i = j
        return bytes(word).hex(), tuple(h)

    def forecast(h):
        prefix = []
        for i in PROBES:
            w, h = trace(h, i)
            prefix.append(w)
        return (*prefix, trace(h, 21)[0], trace(h, 0)[0])

    expected = {}
    for k in "AC":
        funding = {21: P["DEPOSIT"], **Counter(P["OFFERS"][k])}
        # Trigger reachability checked for every surviving trajectory in forecast.
        for w, s in P["forward"](near, order, info):
            P["simulate"](near, order, s, P["END"], 512, Counter(P["OFFERS"][k]))
        outcomes = {
            forecast(P["drain"](near, (*h, feeder), funding)[1])
            for h in P["possibilities"](info)
        }
        assert len(outcomes) == 1
        expected[k] = outcomes.pop()
    return expected


def acquire(row):
    a = run_path(str(HERE / "acquire.py"))
    ids, source = a["setup"](202, False, 1478)
    assert ids == row["ids"]

    def run(k, reverse):
        parent, dates = a["release"](source, ids, a["PULSES"][k], reverse)
        assert dates == row["trials"][k]["at"]
        assert [parent.words(u).tobytes().hex() for u in ids] == row["trials"][k][
            "words"
        ]

        def ask(bank, who):
            at = [len(bank.words(u)) for u in ids]
            a["advance_reserved"](bank, {who: 1}, reverse=reverse)
            assert bank.settled
            return [
                bank.words(u)[n:].tobytes().hex() for u, n in zip(ids, at, strict=True)
            ]

        child = a["reserve"](parent, {0: 14})
        words = [ask(child, u) for u in PROBES]
        for u in (7, 0):
            words.append(ask(a["reserve"](child, {u: 1}), u))
        return words

    result = {}
    for k in "AC":
        result[k] = run(k, False)
        assert result[k] == run(k, True)
    return result


def readout(row, raw, expected):
    def issues(word):
        return sum(v < 3 for v in bytes.fromhex(word))

    obs = {}
    assert set(raw) == {"A", "C"}
    for k, words in raw.items():
        book = row["trials"][k]
        h, _ = AUDIT["ledger"](
            row,
            row["first"],
            list(map(bytes.fromhex, book["words"])),
            {21: 80000},
            Counter(P["OFFERS"][k]),
            book["at"],
        )
        for index, (station, w) in enumerate(zip((*PROBES, 7, 0), words, strict=True)):
            after, _ = AUDIT["ledger"](
                row, h, list(map(bytes.fromhex, w)), {OBS[station]: 1}, {}, {}
            )
            h = after if index < len(PROBES) else h
        obs[k] = tuple(w[0] for w in words)
        assert obs[k] == expected[k]
        assert tuple(map(issues, obs[k])) == (
            3,
            1,
            1,
            3,
            1,
            1,
            2,
            2,
            2,
            1,
            1,
            1,
            2,
            2,
            1,
            2 if k == "A" else 4,
        )
        print(k, obs[k])
    assert obs["A"][:-1] == obs["C"][:-1]
    # The previous eight batch probes return identical six-channel counts
    # while entry 4 changes. This motivated the serial experiment.
    for job in map(str, P["JOBS"]):
        a, c = [row["trials"][k]["jobs"][job] for k in "AC"]
        assert a[0] == c[0]
        for x, y in zip(a[1:], c[1:], strict=True):
            u, v = bytes.fromhex(x[0]), bytes.fromhex(y[0])
            assert Counter(u) == Counter(v) and u[:3] == v[:3] and u[3] != v[3]
    return obs


def check(run=False, write=False):
    row = Q["read"]("challenge.json.gz")
    expected = predict(*Q["visible"](row, Q["read"]("forecast.json")))
    print("Forecast", expected, flush=True)
    path = HERE / "probe.json.gz"
    if run:
        data = json.dumps(acquire(row), sort_keys=True, separators=(",", ":")).encode()
        if write:
            with path.open("xb") as f:
                f.write(compress(data, mtime=0))
        assert data == decompress(path.read_bytes())
    return readout(row, json.loads(decompress(path.read_bytes())), expected)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"], ["--record"]):
        raise SystemExit(
            "Enable assertions. --native checks both traversals. --record creates once."
        )
    check(bool(sys.argv[1:]), sys.argv[1:] == ["--record"])
