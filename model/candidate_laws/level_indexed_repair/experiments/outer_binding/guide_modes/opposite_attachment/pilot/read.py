"""Read science receipts on 195's continuing paid pilot, and verify purchases at matched cuts."""

from collections import Counter
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "read.py"))
RUNS = {
    "early": ((1, 7), 1, (0, 1)),
    "later": ((1, 12), 1, (0, 1)),
    "slower": ((1, 7), 3, (0, 1)),
    "miss_only": ((1,), 1, (0,)),
    "second_only": ((7,), 1, (0,)),
    "blank": ((), 1, ()),
}


def signed(words, chart):
    outgoing, incoming = Counter(), Counter()
    for u, text in words.items():
        for w in bytes.fromhex(text):
            assert 0 <= w < 6
            v = chart[u][int(w >= 3)][w % 3]
            if w < 3:
                outgoing[int(u), v] += 1
            else:
                incoming[v, int(u)] += 1
    assert outgoing == incoming
    return outgoing


def read():
    d = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    old = OLD["F"]["books"](202)
    late = json.loads((HERE.parent / "late.json").read_text())["202"]
    source = 21
    OLD["late"](old, source, 30142, late)
    trials = late["readings"]
    length = []
    for raw in trials:
        _, _, visits = OLD["BASE"]["read_flight"](raw["book"], old["chart"])
        length.append(sum(n for _, n in visits.values()))
    assert length == [2, 14]
    assert [t["ordinal"] for t in trials] == [198979772, 198979773]
    pilot, watch, src = d["motor"], d["target"], d["source"]
    assert (pilot, watch, src) == (152, 195, 1091) and d["marks"] == 36
    chart = d["chart"]
    assert set(d["cases"]) == set(RUNS)
    for name, (marks, rate, shots) in RUNS.items():
        row = d["cases"][name]
        assert (tuple(row["marks"]), row["rate"]) == (marks, rate)
        assert set(row["bids"]) == {"12", "17", "21"}
        edges = signed(row["books"], chart)
        assert len(bytes.fromhex(row["books"][str(pilot)])) == 3 * d["marks"]
        assert all(edges[pilot, v] == d["marks"] for v in chart[str(pilot)][0])
        expected = {}
        for i, j in enumerate(shots):
            assert row["admissions"][i] == [
                1 + 3 * (marks[i] - 1),
                len(expected.get(src, b"")),
            ]
            for idx, tape in trials[j]["book"]:
                u = old["sites"][idx]
                expected[u] = expected.get(u, b"") + bytes.fromhex(tape)
        assert len(row["admissions"]) == len(marks) == len(shots)
        stripped = {}
        date = 0
        hit = []
        for key, text in row["books"].items():
            u = int(key)
            if u == pilot:
                continue
            remaining = bytearray()
            for w in bytes.fromhex(text):
                if w >= 3 and chart[key][1][w - 3] == pilot:
                    if u == watch:
                        date += 1
                else:
                    remaining.append(w)
                    if u == watch:
                        hit.append(date)
            if remaining:
                stripped[u] = bytes(remaining)
        assert stripped == expected and date == d["marks"]
        forecast = [
            mark + (length[shot] - 1) * rate // 3
            for mark, shot in zip(marks, shots, strict=True)
            if shot == 1
        ]
        assert hit == forecast
        for size in (12, 17, 21, 36):
            bid = row if size == 36 else row["bids"][str(size)]
            received = int(bool(hit) and hit[0] < size)
            assert bid["refused"] == ([] if received else [size - 1])
            post = signed(bid["sale"], chart)
            assert sum(post.values()) == size and all(u == watch for u, v in post)
            control = d["cases"]["blank"]
            same = (control if size == 36 else control["bids"][str(size)])["sale"]
            assert bid["sale"] == same
        print(
            name,
            "science bins",
            hit,
            "extra grant for 12/17/21/36 jobs",
            *[len(row["bids"][str(k)]["refused"]) for k in (12, 17, 21)],
            len(row["refused"]),
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    read()
