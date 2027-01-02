"""Forecast a phase comparison and a later purchase on the same trial."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "measured_meter.py"))
T, P = R["T"], R["P"]
FILE = HERE / "meter_transfer.json.gz"
RAW = "645bf16ab2fe78d21ec70d3001b789f7f6c2eefaeb68216de8f9bc2b5cfc58dc"
STARTS = R["SPECIAL"] + [(0, 25), (2, 29)]
BUY = [18, 26]


def acquire():
    lab = run_path(str(HERE / "acquire_price.py"))
    law, a = lab["L"], lab["A"]
    out = []
    for rev in (False, True):
        base = law["Settlement"](
            law["prepare"](0, placement=1, stock=4, seed=1744, reverse_priority=rev)
        ).advance()
        rows = []
        for p in STARTS:
            seq = (
                list(p)
                + list(R["METER"])
                + [1, 0] * 300
                + [32, 32]
                + P["TAIL"]
                + [11]
                + T["COMP"]
                + BUY
            )
            b = law["reserve"](base, seq)

            def clear(batch):
                law["advance_reserved"](b, batch)
                assert b.settled

            for u in p:
                clear([u])
            n = b.words(11).size
            for u in R["METER"]:
                clear([u])
            mark = b.words(11).size
            word = b.words(11)[n:mark].tobytes().hex()
            start = b.credit.copy()
            law["advance_reserved"](b, [1] * 300, limit=0)
            for v, n, m in ((0, 2, 300), (32, 54, 2)):
                while b.credit[v] - start[v] < n:
                    assert not b.settled
                    law["advance_reserved"](b, limit=1)
                law["advance_reserved"](b, [v] * m, limit=0)
            code = 251 + list(b.a.priority[11]).index(0)
            while b.words(11)[mark:].tobytes().count(code) < 113:
                assert not b.settled
                law["advance_reserved"](b, limit=1)
            cut = b.words(11).size - mark
            clear([11])
            clear(P["TAIL"])
            pilot = b.words(11)[mark:].tobytes().hex()
            clear(T["COMP"])
            jobs = []
            for v in BUY:
                before = a["cut"](b)
                clear([v])
                jobs.append(a["since"](b, before))
            assert not b.remaining
            rows.append([word, cut, pilot, jobs])
        out.append([rev, a["since"](base, [0] * 38), rows])
    return json.dumps(out, separators=(",", ":"), sort_keys=True).encode()


def forecast(h, r, slots):
    # Only next payments are needed. No foreign credit or physical time enters.
    expected = P["probe"](list(h), [18], slots)
    turns = list(h)
    dummy = [0] * 38
    lane, out, _ = P["run"](turns, dummy, 1, [1] * 300, True, True)
    _, end, _ = P["run"](turns, dummy, lane, P["TAIL"])
    assert P["B"]["prepare"](turns, T["COMP"]) == list(h)
    return bytes(out[r][11] + end[r][11]), expected


def audit():
    inverse = R["audit"]()
    assert len(inverse) == 10622
    raw = decompress(FILE.read_bytes())
    assert sha256(raw).hexdigest() == RAW
    panels = json.loads(raw)
    assert len(panels) == 2
    for r, (rev, cold, rows) in enumerate(panels):
        assert rev == r and len(rows) == len(STARTS) == 113
        slots, h0, _ = P["X"]["initial"](1744, rev, cold)
        trans = bytes.maketrans(
            bytes(range(251, 254)),
            bytes(251 + R["M"]["DOORS"].index(v) for v in slots[11]),
        )
        results = []
        for word, cut, pilot, jobs in rows:
            h = inverse[bytes.fromhex(word)[:312].translate(trans)]
            w, expected = forecast(h, r, slots)
            code = 251 + slots[11].index(0)
            assert w[:cut].count(code) == 113 and w[cut - 1] >= 251 > w[cut]
            assert w.hex() == pilot and expected == tuple(jobs)
            a, b, gaps = T["seven"](pilot, slots)
            results.append((a, b, gaps, P["count"](jobs[1])))
        readings = dict(zip(STARTS, results, strict=True))
        for p, row in zip(STARTS, rows):
            assert inverse[bytes.fromhex(row[0])[:312].translate(trans)] == tuple(
                P["B"]["prepare"](h0, p)
            )
        for p in ((0, 25), (2, 29), (2, 10, 6), (34, 37, 29), (9, 16, 18), (9, 18, 27)):
            print(p, *["".join(map(str, w)) for w in readings[p]])
        assert len(set(results)) == 54 and len(set(t[:3] for t in results)) == 37
        a, b = [readings[p] for p in ((9, 16, 18), (9, 18, 27))]
        assert a[:3] == b[:3] and (a[-1], b[-1]) == ((3, 1), (3, 3))
        x, y = [
            bytes.fromhex(rows[STARTS.index(p)][0]).translate(trans)
            for p in ((9, 16, 18), (9, 18, 27))
        ]
        assert x[:83] == y[:83] and x[83] == 252 and y[83] == 251
        assert readings[(0, 25)][2].count(3) == 1 and readings[(2, 29)][2].count(3) == 3
        assert readings[(2, 29)][:3] == readings[(34, 37, 29)][:3]
        print(
            rev,
            len(set(results)),
            len(set(t[:3] for t in results)),
            Counter(t[3] for t in results),
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    if sys.argv[1:] == ["--native"]:
        assert acquire() == decompress(FILE.read_bytes())
        print("All transfers match.")
    else:
        audit()
