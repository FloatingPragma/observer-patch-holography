"""Verify local paid words and compare a held receiver with two shape predictions."""

from collections import Counter
from fractions import Fraction as Q
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
DOSE = 65536
BATCH = 128
TOL = 8


def solve(load, active):
    """Turns in the exact finite full-turn comparison, in grants per door."""
    diag = []
    rhs = []
    for i, grants in enumerate(load):
        a = Q(3) - (Q(1, 3) if i in active else 0)
        b = Q(grants)
        if diag:
            a -= 1 / diag[-1]
            b += rhs[-1] / diag[-1]
        assert a > 0
        diag.append(a)
        rhs.append(b)
    x = [Q(0)] * 32
    for i in reversed(range(31)):
        x[i] = (rhs[i] + x[i + 1]) / diag[i]
    return x[:31]


def expected(dose, active):
    load = [0] * 31
    load[19] = dose
    return solve(load, active)


def check_panel(data, chart, side, mode):
    path = data["path"]
    pockets = data["pockets"]
    live = pockets if mode == "on" else pockets[:1]
    workers = set(path + live)
    first = {u: (chart[u][0].index(side[i][0]) + 1) % 3 for i, u in enumerate(path)}
    for u in live:
        outside = next(v for v in chart[u][0] if v not in path)
        first[u] = (chart[u][0].index(outside) + 1) % 3
    totals = Counter()
    results = {}
    blocks = data["panels"][mode]
    assert len(blocks) == DOSE // BATCH
    for index, block in enumerate(blocks, 1):
        issued, received = Counter(), Counter()
        for raw, tape in block.items():
            u = int(raw)
            balance = int(u in workers) + BATCH * int(u == path[19])
            for w in bytes.fromhex(tape):
                assert 0 <= w < 6
                if w < 3:
                    assert u in workers and balance >= 2 and w == first[u]
                    first[u] = (w + 1) % 3
                    balance -= 1
                    issued[u, chart[u][0][w]] += 1
                else:
                    payer = chart[u][1][w - 3]
                    received[payer, u] += 1
                    balance += 1
            if u in workers:
                assert balance == 1
        assert issued == received
        assert sum(n for (_, v), n in received.items() if v not in workers) == BATCH
        totals.update(received)
        dose = index * BATCH
        if dose in (DOSE // 2, DOSE):
            counts = [totals[path[19 + d], side[19 + d][0]] for d in range(1, 9)]
            prediction = expected(dose, {11, 19} if mode == "on" else {11})
            assert all(abs(v - prediction[i]) <= 4 for i, v in enumerate(counts, 20))
            results[dose] = counts
    return results


def fourth_guide(c):
    # F[12-d] is the finite right-hand response at contact distance d.
    f = [0, 1]
    for _ in range(11):
        f.append(3 * f[-1] - f[-2])
    ratio = Q(f[8], f[9])
    return (c - TOL) * ratio - TOL, (c + TOL) * ratio + TOL


def fourth_inverse(a, b, c):
    # For y_i=A+B/(R+i*h), 4*d1*d3=(d1+d2)*(d2+d3).
    # d3 increases with d2 and decreases with d1 on the enrolled ranges.
    def drop(d1, d2):
        assert 3 * d1 > d2 > 0
        return Q((d1 + d2) * d2, 3 * d1 - d2)

    d1, d2 = a - b, b - c
    return (
        c - 2 * TOL - drop(d1 - 2 * TOL, d2 + 2 * TOL),
        c + 2 * TOL - drop(d1 + 2 * TOL, d2 - 2 * TOL),
    )


def bounds(interval):
    low, high = interval
    return -(-low.numerator // low.denominator), high.numerator // high.denominator


def audit(data):
    path = data["path"]
    chart = {int(u): row for u, row in data["doors"].items()}
    assert len(path) == len(set(path)) == 31
    side = []
    for i, u in enumerate(path):
        adjacent = [path[k] for k in (i - 1, i + 1) if 0 <= k < 31]
        side.append([v for v in chart[u][0] if v not in path])
        assert set(chart[u][0]) == set(adjacent + side[-1])
    assert [len(s) for s in side] == [2] + [1] * 29 + [2]
    assert len({u for row in side for u in row}) == 33
    assert data["pockets"] == [side[i][0] for i in (11, 19)]
    for i, u in zip((11, 19), data["pockets"], strict=True):
        assert set(chart[u][0]) & set(path + data["pockets"]) == {path[i]}
    on, off = [check_panel(data, chart, side, m) for m in ("on", "off")]
    half = [a - b for a, b in zip(on[DOSE // 2], off[DOSE // 2], strict=True)]
    full = [a - b for a, b in zip(on[DOSE], off[DOSE], strict=True)]
    guide = bounds(fourth_guide(full[2]))
    rival = bounds(fourth_inverse(*full[:3]))
    assert guide[0] <= full[3] <= guide[1] and rival[1] < guide[0]
    assert full[5] > TOL and not full[7] > TOL
    assert Q((60 - 30) * (20 - 15), (60 - 20) * (30 - 15)) == Q(1, 4)
    a, b, c, d = full[:4]
    ratio = Q((a - b) * (c - d), (a - c) * (b - d))
    return dict(
        on=on[DOSE],
        off=off[DOSE],
        half=half,
        full=full,
        guide=guide,
        rival=rival,
        cross=ratio,
    )


def main():
    result = {}
    for level in (3, 202):
        with gzip.open(HERE / f"level{level}.json.gz") as f:
            result[level] = audit(json.load(f))
        print(level, result[level], flush=True)
    assert result[3]["full"] == result[202]["full"]
    replay = json.loads((HERE / "replay.json").read_text())
    assert replay["id"] == "remote-return-counts" and replay["rows"] == [
        "OW-20",
        "OW-31",
    ]
    frames = replay["frames"]
    assert all((HERE / f["evidence"]).is_file() for f in frames)
    cells = [[row["value"] for row in frame["values"]] for frame in frames]
    for report in result.values():

        def joined(values):
            return " / ".join(f"{n:,}" for n in values)

        assert cells[0] == [f"{DOSE:,}", joined(report["full"][:3])]
        intervals = ["–".join(str(n) for n in report[k]) for k in ("guide", "rival")]
        assert cells[1] == [
            " / ".join(intervals),
            joined((report["on"][3], report["off"][3])),
            str(report["full"][3]),
        ]
        assert cells[2] == [joined(report["full"][4:]), f"{float(report['cross']):.5f}"]
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
