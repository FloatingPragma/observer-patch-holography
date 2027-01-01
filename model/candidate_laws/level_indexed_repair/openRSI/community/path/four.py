"""Extend only the length of the Level 2 arm. Check both local arrival orders."""

from dataclasses import replace
from gzip import compress, decompress
import json
from pathlib import Path
from hashlib import sha256
from itertools import product
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
SITES = [25, 2, 7, 0, 33, 38]
PROBE = run_path(str(HERE / "arms.py"))


def acquire(control, reverse):
    import numpy as np

    sys.path.insert(0, str(HERE.parents[2]))
    from engine import Settlement
    from opening import prepare

    t, p, a, b, c, d = SITES
    base = prepare(2, reverse_priority=reverse)
    active = np.zeros_like(base.active)
    active[SITES] = True
    assert base.active[SITES].all()
    near = np.full_like(base.near, base.sink)
    priority = np.full_like(base.priority, -1)
    hand = base.hand.copy()
    for k, u in enumerate(SITES):
        near[u] = [v if active[v] else base.sink for v in base.near[u]]
        peers = [i for i in base.priority[u] if i >= 0 and active[i]]
        assert sorted(peers) == sorted(
            v for j, v in enumerate(SITES) if abs(j - k) == 1
        )
        priority[u, : len(peers)] = peers
        hand[u] = (
            near[u]
            .tolist()
            .index(
                [
                    p,
                    a,
                    b,
                    c,
                    b if control == "short" else d,
                    base.sink if control == "exit" else c,
                ][k]
            )
        )
    stock = active.astype(np.int32)
    stock[t] += 600
    opening = replace(
        base,
        active=active,
        near=near,
        priority=priority,
        hand=hand,
        stock=stock,
        mask=np.zeros_like(base.mask),
    )
    first = Settlement(opening).advance()
    other = Settlement(opening).advance(reverse=True)
    assert first.settled and other.settled and np.array_equal(first.tape, other.tape)
    assert first.stock[base.sink] == 600
    return dict(
        control=control,
        reverse=reverse,
        sites=SITES,
        addresses=[base.address(i) for i in SITES],
        near=near[SITES].tolist(),
        priority=priority[SITES].tolist(),
        hand=hand[SITES].tolist(),
        words=[first.words(i).tobytes().hex() for i in SITES],
    )


def read(row):
    assert row["sites"] == SITES

    def peer(i, k):
        return row["near"][i][k] if k < 3 else row["priority"][i][k - 3]

    raw = [bytes.fromhex(w) for w in row["words"]]
    books = []
    for i, words in enumerate(raw):
        ready = row["hand"][i]
        units = 601 if i == 0 else 1
        labels = []
        for k in words:
            assert k < 6
            u = peer(i, k)
            name = "TPABCD"[SITES.index(u)] if u in SITES else "X"
            if k < 3:
                assert k == ready and units > 1
                units -= 1
                ready = (ready + 1) % 3
                labels.append(name.lower())
            else:
                units += 1
                labels.append(name)
        assert units == 1
        books.append("".join(labels))
    for i, k in enumerate("TPABCD"):
        for j, h in enumerate("TPABCD"):
            assert books[i].count(h.lower()) == books[j].count(k)
    _, p, a, b, c, d = books
    local = [
        [SITES.index(v) - 2 if v in SITES else 4 for v in r] for r in row["near"][2:]
    ]
    s = tuple((h - 1) % 3 for h in row["hand"][2:])
    phase = PROBE["index"](local, s)

    def total(n):
        return PROBE["replies"](4, phase, n)

    n = p.count("a")
    assert p.count("A") == total(n)
    marks = [i for i, k in enumerate(p) if k == "a"]
    early = [total(j) - p[:idx].count("A") for j, idx in enumerate(marks)]
    assert (n, total(n)) == (88, 34)
    assert early == [int((21 * j + phase) % 55 == 0) for j in range(n)]
    assert phase == {"long": 34, "short": 36, "exit": 32}[row["control"]]
    if row["control"] == "long":
        assert a.startswith("PbPBpx" if row["reverse"] else "PbBPpx")
        assert b.startswith("AcCa") and c.startswith("BdDb") and d.startswith("Cc")
        assert early[1] == 1
    elif row["control"] == "exit":
        assert d.startswith("Cx") and early[1] == 0 and total(1) == 0
    else:
        assert c.startswith("Bb") and early[1] == 0 and total(1) == 1

    # At purchase 64 P can reconstruct the phase without access to any
    # downstream book or opening hand, using purchases 10 through 63.
    seen = [p[:mark].count("A") for mark in marks]
    hist = PROBE["recover"](4, [v - seen[9] for v in seen[10:64]], 1)
    assert sorted(hist) == [0] * 54 + [1]
    origin = hist.index(1)
    assert origin == (phase - 1 + 9 * 21) % 55
    arrivals = [i for i, k in enumerate(a) if k == "P"]
    hits = 0
    for j in range(64, n):
        i = arrivals[j]
        both = a[i : i + 2] == "PB" if row["reverse"] else a[i - 1 : i + 1] == "BP"
        forecast = (origin + 1 + (j - 9) * 21) % 55 == 0
        assert forecast == both
        hits += int(both)
    assert hits == int(row["control"] == "short")
    print(
        row["control"],
        row["reverse"],
        p[:16],
        a[:12],
        b[:9],
        c[:9],
        d[:7],
        phase,
        n,
        total(n),
        sum(k != 0 for k in early),
        max(early),
    )


# P, A, B, C, D, collector. A P-to-T issue leaves this driven subsystem.
# During the claimed interval T supplies one unit at each eligible visit.
near = ((5, 1, 5), (0, 5, 2), (3, 1, 5), (5, 4, 2), (5, 5, 3))
doors = [[v - 1 for v in q] for q in near[1:]]


def step(start):
    s, sur = start
    stock = list(sur) + [0]
    h = list(s)
    hits = 0
    for k in range(3):
        stock[0] += 1
        new = False
        for seq in ([1, 3], [0, 2, 4]):
            for i in seq:
                assert stock[i] <= 2
                for _ in range(stock[i]):
                    stock[i] -= 1
                    j = near[i][h[i]]
                    stock[j] += 1
                    hits += int(j == 0)
                    h[i] = (h[i] + 1) % 3
                    new |= (i, j) == (0, 1)
        if new:
            return (tuple(h), tuple(stock[:5])), hits
    raise AssertionError()


def proof():
    # Start just after P's first payment into A. Each entry of this finite
    # table must predict both the recorded carry at A and the next entry.
    table = {}
    exceptions = []
    for init in product(range(3), repeat=4):
        p = PROBE["index"](doors, init)
        current = ((2, *[(i + 1) % 3 for i in init]), (0, 1, 0, 0, 0))
        tot = 0
        for k in range(1, 10):
            current, reply = step(current)
            tot += reply
            if tot != (p - 1 + 21 * k) // 55:
                exceptions.append((init, k))
                assert tot == (p + 21 * k) // 55
        assert table.setdefault((p + 21 * 9) % 55, current) == current
    assert len(exceptions) == 13 and len(set(i for i, k in exceptions)) == 13
    assert max(k for i, k in exceptions) == 8
    assert set(table) == set(range(55))
    for q, start in table.items():
        assert start[1] == (0, 1 + int(q == 0), 0, 0, 0)
        after, reply = step(start)
        assert after == table[(q + 21) % 55]
        assert reply == ((q - 1) % 55 + 21) // 55
    print("81 starts, 13 early exceptions, all 55 transitions checked")


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--native"], ["--record"]):
        raise SystemExit("Enable assertions. Options: --native or --record.")
    file = HERE / "four.json.gz"
    if sys.argv[1:]:
        data = json.dumps(
            [
                acquire(control, reverse)
                for control in ("long", "short", "exit")
                for reverse in (False, True)
            ],
            sort_keys=True,
        ).encode()
        if sys.argv[1:] == ["--record"]:
            with file.open("xb") as out:
                out.write(compress(data, mtime=0))
        assert data == decompress(file.read_bytes())
    proof()
    records = decompress(file.read_bytes())
    assert (
        sha256(records).hexdigest()
        == "228966a3dc0b5f6eb96077cf462c8257eaee4db10c86a8c814e3c2819fa944fd"
    )
    for row in json.loads(records):
        read(row)


if __name__ == "__main__":
    main()
