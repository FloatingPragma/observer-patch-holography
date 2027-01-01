"""Read the phase comparison only from issued triples and local receipts."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "check.py"))
K = run_path(str(HERE / "protocol.py"))
DIGEST = "5fd03273028092cb2e8d68eca4614729f1cc593cfa0943ed977140f0844dd0fc"
NAMES = "ZLRTS"
TARGET = (
    (8, 2, 2, 2, 2),
    (2, 8, 2, 4, 6),
    (2, 2, 8, 6, 4),
    (2, 4, 6, 8, 2),
    (2, 6, 4, 2, 8),
)


def bits(s, j):
    return tuple(int(BASE["sign"](x, j)) for x in s)


def ticket(s, cut):
    return [bits(s, j) for j in range(cut + 12, cut + 20)]


def readings(before, after):
    return tuple(
        (a, c, a, d, b, c, x, w, y, z)
        for (a, b, c, d), (x, y, z, w) in zip(before, after, strict=True)
    )


def counts(pairs):
    result = []
    for j in range(0, 10, 2):
        table = Counter(pair[j : j + 2] for pair in pairs)
        assert table[0, 0] == table[1, 1] and table[0, 1] == table[1, 0]
        result.append(table[0, 0] + table[1, 1])
    return tuple(result)


def stream(lab, row, axis, pole, first, boundary):
    assert row["stock"] == K["opening"](axis, pole)
    assert row["actions"] == K["actions"](axis, first)
    assert [sum(x) for x in row["actions"]] == [6, 4, 4, 6] * 2
    assert [sum(x) for x in zip(*row["actions"][:4])] == [
        sum(x) for x in zip(*row["actions"][4:])
    ]
    BASE["replay"](lab, row, None, None)
    s = BASE["buyer"](lab, row, 0, 448)[1] + BASE["buyer"](lab, row, 1, 448)[1]
    # Use each opening lead and each deposited amount. Check the complete
    # periodic word, not just the four-group signs chosen for the table.
    phase = [row["stock"][u] - 1 + 3 * (row["stock"][u + 1] - 1) for u in (2, 4, 6, 8)]
    template = s[0][:8]
    assert sum(template) == 3
    for left, right, dose in zip(
        (0, *K["CUTS"]), (*K["CUTS"], 448), [[0] * 8] + row["actions"], strict=True
    ):
        for i, b in enumerate(s):
            phase[i] += dose[2 * i] + 3 * dose[2 * i + 1]
            for j in range(left + 12, right - 1):
                assert b[j] == template[(j + phase[i]) % 8], (
                    axis,
                    pole,
                    first,
                    left,
                    right,
                    i,
                    j,
                )
            # H has issued to D at the grant cut but the reply has not
            # been received. Do not classify it as a pre-grant reading.
            j = right - 1
            expected = template[(j + phase[i]) % 8]
            if b[j] != expected:
                assert i == 3 and right in K["CUTS"] and b[j] == 1
                next_near = row["actions"][K["CUTS"].index(right)][6]
                assert next_near > 0
                boundary[next_near] += 1
    return s


def score(s, first):
    for cycle in (0, 192):
        # Every window of eight consecutive starts that fits the retained block.
        for delta in range(9):
            pre = ticket(s, cycle + 64 + delta)
            mid = ticket(s, cycle + 96 + delta)
            end = ticket(s, cycle + 160 + delta)
            assert pre == end
            assert all(
                (a, c) == (x, z)
                for (a, b, c, d), (x, y, z, w) in zip(pre, mid, strict=True)
            )
            if first == int(cycle == 0):
                answer = readings(pre, mid)
                if not delta:
                    saved = answer
                assert counts(answer) == counts(saved)
            else:
                assert mid == pre
        assert ticket(s, cycle) == ticket(s, cycle + 192)
    return saved


def check(lab, boundary):
    results = {}
    reports = set()
    for axis, pole in product(NAMES, (0, 1)):
        streams = []
        for first in range(2):
            row = lab["rows"][K["name"](axis, pole, first)]
            s = stream(lab, row, axis, pole, first, boundary)
            report = score(s, first)
            expected = tuple(abs(8 * pole - n) for n in TARGET[NAMES.index(axis)])
            assert counts(report) == expected
            assert results.setdefault((axis, pole), report) == report
            streams.append(s)
            # A fixed buyer, one paired answer at each origin, before
            # inspecting the other buyer's book or any earlier history.
            for a, b, c, d in ticket(s, 96 if first else 288):
                if axis in "LT":
                    assert (a == b) == (axis == "T")
                if axis in "RS":
                    assert (c == d) == (axis == "S")
        for i in (0, 2):
            assert streams[0][i] == streams[1][i]
        reports.add(counts(report))
    assert len(reports) == 10
    for pole in range(2):
        for j in (0, 1, 2, 5, 6, 9):
            assert (
                len({tuple(x[j] for x in results[axis, pole]) for axis in "LRTS"}) == 1
            )
    return {k: counts(v) for k, v in results.items()}


def geometry():
    # Dot products in orthogonal coordinates with lengths
    # 1, sqrt(3)/2 and sqrt(2/3). Scale first two coordinates by 2 and 3.
    xyz = ((2, 0, 0), (-1, 3, 0), (-1, -3, 0), (-1, -1, 1), (-1, 1, -1))
    for i, (a, b, c) in enumerate(xyz):
        for j, (x, y, z) in enumerate(xyz):
            assert 3 * a * x + b * y + 8 * c * z == 3 * (TARGET[i][j] - 4)
    for j in range(3):
        assert TARGET[1][j] + 2 * TARGET[2][j] == 3 * TARGET[3][j]
    assert (TARGET[1][3] + 2 * TARGET[2][3]) == 16 < 3 * TARGET[3][3]


def main():
    geometry()
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    labs = json.loads(raw)
    assert [
        (lab["level"], lab["side"], lab["priority_reversed"]) for lab in labs
    ] == list(product((2, 202), (1, 2), (False, True)))
    boundary = Counter()
    for lab in labs:
        assert len(lab["rows"]) == 20
        stats = check(lab, boundary)
        print(
            lab["level"],
            lab["side"],
            lab["priority_reversed"],
            "all 10 preparations and both test orders",
        )
    assert boundary == {1: 32, 2: 248, 3: 48, 4: 32, 5: 48}
    print("D replies across a grant changed", boundary.total())
    print([stats[i, 0] for i in NAMES])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
