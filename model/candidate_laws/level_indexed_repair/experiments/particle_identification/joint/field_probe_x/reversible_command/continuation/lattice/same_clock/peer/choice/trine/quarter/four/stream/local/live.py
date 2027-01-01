"""Admit probes by 0's entry count alone, without a clearance signal."""

from collections import Counter
from gzip import compress, decompress
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "questions.py"))
START = 87706
LENGTHS = (5, 1, 1, 5, 1, 1, 3, 3, 3, 1, 1, 1, 3, 3)
BASE = START + sum(LENGTHS)


def plan(i):
    pos = START
    for n in LENGTHS:
        yield pos, 1
        pos += n
    a, b = T["JOBS"][i]
    yield pos, a
    yield pos + (19, 11)[i], b


def acquire():
    engine = run_path(str(HERE / "acquire.py"))

    def trial(rev, k, reverse):
        ids, a = engine["setup"](202, rev, 1478)
        parent, _ = engine["pulse"](a, ids, engine["PULSES"][k], reverse)

        def run(i):
            bank = engine["reserve"](parent, {0: 22})
            for end, amount in plan(i):
                while True:
                    now = int(bank.credit[0] + bank.debit[0])
                    if now >= end:
                        break
                    bank.advance(limit=max(1, (end - now) // 3), reverse=reverse)
                    assert (
                        not bank.settled or int(bank.credit[0] + bank.debit[0]) >= end
                    )
                assert now == end
                engine["advance_reserved"](bank, {0: amount}, limit=0)
            bank.advance(reverse=reverse)
            assert bank.settled
            assert {n: t for (u, n), t in bank.funding_log.items() if u == 0} == {
                n: (v,) for n, v in plan(i)
            }
            return [bank.words(u).tobytes().hex() for u in ids]

        return [run(i) for i in (0, 1)]

    rows = []
    for rev in (False, True):
        for k in "AC":
            row = trial(rev, k, False)
            assert row == trial(rev, k, True)
            rows.append(row)
    return rows


def readout(books):
    saved = json.loads(decompress((HERE / "questions.json.gz").read_bytes()))
    out = {}
    for (rev, k), row, settings in zip(
        ((r, k) for r in (False, True) for k in "AC"), saved, books, strict=True
    ):
        assert len(settings) == 2
        for i, words in enumerate(settings):
            data = list(map(bytes.fromhex, words))
            T["AUDIT"]["ledger"](
                row,
                row["first"],
                data,
                {21: 80000},
                Counter(T["P"]["OFFERS"][k]),
                row["at"],
                list(plan(i)),
            )
            w = data[0]
            assert w[:START].hex() == row["words"][0]
            matched = w[START:BASE].hex() == "".join(step[0] for step in row["steps"])
            same = w[BASE:].hex() == "".join(step[0] for step in row["trials"][i])
            assert matched and same and len(w) == BASE + 20
            print(rev, k, i, matched, same, "".join(map(str, w[BASE:])))
            out[rev, k, i] = w[START:]
    for rev in (False, True):
        assert out[rev, "A", 0] == out[rev, "C", 0]
        a, c = (out[rev, k, 1] for k in "AC")
        assert a[:-6] == c[:-6] and a[-5] == 1 and c[-5] >= 3
        assert all(
            Counter(out[rev, k, i][-20:])
            == Counter({0: 5, 1: 4, 2: 5, 3: 2, 4: 2, 5: 2})
            for k in "AC"
            for i in (0, 1)
        )
    return out


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"], ["--record"]):
        raise SystemExit(
            "Enable assertions. --native checks both traversals. --record creates once."
        )
    path = HERE / "live.json.gz"
    if sys.argv[1:]:
        data = json.dumps(acquire(), separators=(",", ":")).encode()
        if sys.argv[1:] == ["--record"]:
            with path.open("xb") as f:
                f.write(compress(data, mtime=0))
        assert data == decompress(path.read_bytes())
    readout(json.loads(decompress(path.read_bytes())))
