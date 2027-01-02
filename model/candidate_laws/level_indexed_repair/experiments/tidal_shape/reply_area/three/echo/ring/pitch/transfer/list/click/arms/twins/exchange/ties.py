"""Reconstruct the sponsor and worker clock constraints from signed arrivals."""

from collections import defaultdict
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FIT = run_path(str(HERE / "fit.py"))
P, U = FIT["P"], FIT["U"]
DIGEST = "ec793243d16c64834f19534a16434c611ad754874425d0d611317b6e80b870a0"


def records():
    raw = decompress((HERE / "three_probes.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    return json.loads(raw)


def read(row):
    """At each home write arrivals by payer and issues by negative destination."""
    slots = P["slots"](row[0])
    return {
        u: tuple(
            slots[u][x - 3] if x >= 3 else -P["NEAR"][i][x]
            for x in bytes.fromhex(row[7][i])
        )
        for i, u in enumerate(U)
    }


def initial(row):
    q = read(row)

    def tie(u, v):
        return (v, u) if row[0] else (u, v)

    assert q[8][:8] == (19, -21, 19, -3, 19, -19, *tie(19, 21))
    assert q[21][:4] == (8, -38, 38, -8)
    assert q[38][:4] == (21, -23, 23, -21)
    assert q[3][:2] == (8, -10)
    assert q[23][:8] == (40, -40, *tie(38, 40), -10, -38, *tie(10, 40))
    assert q[10][:4] == (*tie(3, 23), -23, -42)


def fifth(row):
    """Direct hold, first overload. Rebuild dates only after fixing D=2."""
    key = row[:6]
    assert key[1:] == [0, 0, 0, 2, "111"]
    agenda = {u: [(60 if u in (8, 23) else 30, 1)] for u in U[1:7]}
    for i in range(3):
        agenda[8].append((114 + 11 * i, 1))
        agenda[23].append((118 + 11 * i, 1))
    raw, marks, log, _, incoming, outgoing = FIT["forecast"](*key, agenda)
    assert raw == row[7] and sorted(log) == sorted(row[6])
    assert marks[0] == row[8][0] and marks[7] == row[9][0]
    # All six workers start with one unit after the direct preparation.
    # All local intakes through the first overfull burst turn around without
    # any carry. This makes the preceding dates independent of W <= 4.
    overloads = []
    for i, u in enumerate(U[1:7], 1):
        grants = {k: g for h, k, g in log if h == u}
        supply = 1
        batches = defaultdict(list)
        x, y = iter(incoming[i]), iter(outgoing[i])
        for j, op in enumerate(bytes.fromhex(raw[i])):
            if op >= 3:
                t = next(x)
                supply += 1
            else:
                t = next(y)
                supply += grants.get(j, 0)
                supply -= 1
            batches[t].append((op, supply))
        dates = sorted(set(t for t in incoming[i] if t < 312))
        assert all(b - a >= 4 for a, b in zip(dates, dates[1:]))
        for t, events in batches.items():
            if t > 312:
                continue
            if events[0][0] >= 3:
                assert t + 1 in batches and batches[t + 1][0][0] < 3
            else:
                assert t - 1 in batches and batches[t - 1][0][0] >= 3
                if events[-1][1] != 1:
                    overloads.append((u, t, events[-1][1]))
    assert overloads == [(23, 312, 2)]
    assert outgoing[4][118:122] == [312, 312, 312, 316]
    assert incoming[4][120] == 315 and outgoing[7][236] == 314
    assert outgoing[5][61:63] == [314, 318] and outgoing[1][121] == 318
    q = read(row)
    assert q[23][238:243] == (-10, -38, -40, 40, -10)
    assert [v for v in q[10] if v < 0][61:63] == [-42, -3]
    assert [v for v in q[8] if v < 0][121] == -3
    assert [v for v in q[3] if v > 0][60:62] == ([10, 8] if row[0] else [8, 10])


def differences(A, B, delta, W, D=2):
    # Departure time differences. Flights into the same detector cancel.
    x = delta + D + max(B, W)
    return (
        3 * D - delta - B,
        2 * D + max(A, W) - x,
        x + D - delta - 2 * B,
        max(x + 2 * D, 4 * D + W, 2 * D + W) - 3 * A,
    )


def check(rows):
    direct = [r for r in rows if r[2] == 0]
    assert len(direct) == 192
    assert [r[1:6] for r in direct if r[0]] == [r[1:6] for r in direct if not r[0]]
    for row in direct:
        initial(row)
    pair = [r for r in direct if r[1:6] == [0, 0, 0, 2, "111"]]
    assert [r[0] for r in pair] == [False, True]
    for row in pair:
        fifth(row)
    for W in (F(7, 2), 4):
        assert differences(4, 4, 2, W) == (0, 0, 0, 0)
        assert (314 + W == 318) == (W == 4)
    assert differences(4, 4, 1, 4)[0] == 1
    assert differences(4, 4, 2, 4, D=3)[0] == 3
    print(
        len(direct), "direct settings, four early ties. Fifth tie on both priorities."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check(records())
