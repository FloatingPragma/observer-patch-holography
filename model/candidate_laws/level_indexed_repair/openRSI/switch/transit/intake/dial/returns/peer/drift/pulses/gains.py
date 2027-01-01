"""Compare 131's two intervals with all available opposite-lane credit gains."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "further.py"))
D = F["D"]
ARR = run_path(str(HERE / "arrival.py"))
READERS = (16, 102, 250, 268, 272)


def acquire():
    lab = run_path(str(HERE.parents[3] / "radar/dispatch_acquire.py"))
    plans = {
        f"further7-{u}": (
            (46, 14, 1),
            *((None, t, 7) for t in lab["BUYERS"]),
            (None, u, 1),
            (None, 135, 2),
        )
        for u in lab["BUYERS"]
    }
    for row in lab["SET"]["NATIVE"]["SOURCE"].values():
        assert row["collar"]["grants"].setdefault("135", 0) == 0
    records = {}
    lab["take"](
        records,
        "B",
        lab["SET"]["SOURCE"]["B"],
        plans,
        None,
        tuple((v, 131) for v in READERS),
    )
    old = D["archive"]("further", F["FURTHER"])
    assert set(records) == set(old) and all(
        v["panel"] == old[k]["panel"] for k, v in records.items()
    )
    data = {k: {u: m["131"] for u, m in v["marks"].items()} for k, v in records.items()}
    return json.dumps(data, separators=(",", ":"), sort_keys=True).encode()


DIGEST = "03f3e1537eb7c01dc405d934e1e20fe17b3799467c6dfc22e8d3b94c3c5d47b1"


def ledger():
    raw = decompress((HERE / "gains.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    native = json.loads(raw)
    D["DIGESTS"]["further"] = (F["FURTHER"], 12)
    result = {}
    matches = set()
    for key, w, r, marks in D["panels"]("further"):
        u = int(key.split("-")[-1])
        n, _ = F["P"]["lengths"](w, r)
        _, reports = ARR["prior"](w, r, key, 29)
        # Include all paths from the opening, even those carrying pre-cut marks.
        stops = [i for i, e in enumerate(w[131], 1) if e == (1, 170)][26:29]
        credits = [23 + sum(f for f, _ in w[131][:j]) for j in stops]
        assert len(reports) == credits[-1] == 124
        assert set(native[key]) == set(map(str, READERS))
        for v in READERS:
            assert native[key][str(v)][:101] == [m.get(v, 0) for m in reports[23:]]
        rows = []
        for j in (0, 1):
            left, right = stops[j : j + 2]
            h, k = credits[j : j + 2]
            row = Counter(w[131][left:right])
            row.update(
                {
                    v: reports[k - 1].get(v, 0) - reports[h - 1].get(v, 0)
                    for v in reports[-1]
                    if v % 2 == 0
                }
            )
            assert min(row.values()) >= 0 and row[1, 170] == 1
            row["target"] = n[27 + j] - n[26 + j]
            rows.append(row)
        expected = {31: (8, 4), 50: (8, 10)}.get(u, (6, 6))
        assert tuple(x["target"] for x in rows) == expected
        if all(2 * x[16] == x["target"] for x in rows):
            matches.add(u)
        for row in rows:
            val = 20 * row[102] + 2 * row[250] + 11 * row[268] + 3 * row[272]
            assert val == (63 if u == 71 else 23 + 11 * row["target"])
        result[u] = rows
    assert matches == {14, 25, 27, 31} and sorted(result) == sorted(D["BUYERS"])
    return [v for u in sorted(result) for v in result[u]]


def check():
    rows = ledger()
    channels = set().union(*rows) - {"target"}
    assert len(channels) == 121
    assert sum(any(row[v] for row in rows) for v in channels) == 114
    absolute = [
        0,
        0,
        -43,
        -6,
        0,
        0,
        0,
        0,
        0,
        12,
        0,
        0,
        0,
        -33,
        0,
        -32,
        8,
        0,
        0,
        0,
        -12,
        33,
        47,
        26,
    ]
    assert sum(absolute) == 0 and sum(map(abs, absolute)) == 252

    def dot(weights, source):
        return sum(t * row[source] for t, row in zip(weights, rows, strict=True))

    assert dot(absolute, "target") == 172
    assert max(dot(absolute, v) for v in channels) == 0

    # Multiply the affine separating inequality by the positive denominator.
    for n, d, prices in [
        (0, 3, [-716, -2844, 2216, 936, -96]),
        (23, 11, [-3139, -12981, 9904, 4329, -444]),
    ]:
        weights = [0] * 24
        weights[14:16] = [37 * n + 416 * d, -81 * (n + 8 * d)]
        weights[20:22] = [-60 * (n + 10 * d), 60 * (n + 8 * d)]
        for i, price in zip((0, 1, 6, 8, 11), prices, strict=True):
            weights[2 * i : 2 * i + 2] = [price, -price]
        assert max(dot(weights, v) for v in channels) == 0
    print("24 intervals, 121 channels, 60 native registrations, sharp P/C floor 23/11")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--acquire"]):
        raise SystemExit("Enable assertions. Use --acquire for both traversals.")
    if sys.argv[1:]:
        assert sha256(acquire()).hexdigest() == DIGEST
    check()
