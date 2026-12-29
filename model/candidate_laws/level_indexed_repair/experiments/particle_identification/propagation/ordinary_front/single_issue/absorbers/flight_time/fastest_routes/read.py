"""Reconstruct the causal fork in the joint report and bound every native shortcut."""

from collections import Counter, deque
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PI = HERE.parents[5]
GEOM = run_path(str(PI / "levels.py"))
A, B = (158, 155, 138, 229, 252, 255), (158, 155, 148, 243, 252, 255)


def distances(level, source, limit=5):
    door = GEOM["door"]
    lengths = {source: 0}
    queue = deque([source])
    while queue:
        u = queue.popleft()
        if lengths[u] == limit:
            continue
        for k in range(3):
            v, back = door(level, u, k)
            assert door(level, v, back) == (u, k)
            if v not in lengths:
                lengths[v] = lengths[u] + 1
                queue.append(v)
    return lengths


def geometry():
    # Removing collector and boundary restrictions can only shorten routes.
    contacts = {
        (u, k)
        for route in (A, B)
        for u, v in zip(route, route[1:])
        for k in range(3)
        if GEOM["door"](202, u, k)[0] == v
    }
    for level in range(3, 203):
        for u, k in contacts:
            v, back = GEOM["door"](202, u, k)
            assert GEOM["door"](level, u, k) == (v, back)
            assert not GEOM["drains"](level, u) and not GEOM["drains"](level, v)
        ds, du, dv = (distances(level, u) for u in (158, 138, 148))
        assert [ds[u] for u in A] == [ds[u] for u in B] == list(range(6))
        assert du[148] == dv[138] == 2
        assert du[255] == dv[255] == 3
        assert ds[138] + du[148] + dv[255] == ds[148] + dv[138] + du[255] == 7
    assert GEOM["door"](2, 138, 2)[0] == 389


def read(level):
    data = json.loads(gzip.decompress((HERE / f"level{level}.json.gz").read_bytes()))
    expected = {
        "both": 7,
        "erased source": 6,
        "source held": 2,
        "one unlabelled": 3,
        "other unlabelled": 5,
        "both unlabelled": 1,
        "gate 229": 5,
        "gate 243": 3,
        "gate both": None,
        "one via 138": 3,
        "one via 148": 5,
    }
    assert len(data["rows"]) == 2 * len(expected)
    for mode, payload in expected.items():
        for reverse in (0, 1):
            logs = data["rows"][f"{mode}/{reverse}"]
            issues, receipts = [], []
            for name, book in logs.items():
                u = int(name)
                out, inc = data["charts"][name]
                if u == 252 and reverse:
                    inc = inc[::-1]
                for t, words in book:
                    for w in bytes.fromhex(words):
                        op = w & 7
                        assert op < 6
                        if op < 3:
                            issues.append((t, u, out[op], w >> 3))
                        else:
                            receipts.append((t, inc[op - 3], u, w >> 3))
            assert Counter(issues) == Counter(receipts)
            heard = [(t, u, mask) for t, u, v, mask in receipts if v == 255]
            assert heard == ([] if payload is None else [(5, 252, payload)])
            active = {
                route[2]
                for route in (A, B)
                if any(v == route[2] and t == 2 for t, _, v, _ in receipts)
            }
            single = {"source held": {138}, "one via 138": {138}, "one via 148": {148}}
            assert active == single.get(mode, {138, 148})
            if mode == "both":
                expected_issues = [
                    (1, 158, 155, 1),
                    (2, 155, 138, 1),
                    (2, 155, 148, 1),
                    (3, 138, 229, 3),
                    (3, 148, 243, 5),
                    (4, 229, 252, 3),
                    (4, 243, 252, 5),
                    (5, 252, 255, 7),
                    (5, 252, 243, 7),
                ]
                assert Counter(issues) == Counter(expected_issues)
                priority = data["charts"]["252"][1][:: (-1 if reverse else 1)]
                assert [u for _, u, v, _ in receipts if v == 252] == [
                    u for u in priority if u in (229, 243)
                ]
            assert [(u, v) for _, u, v, _ in issues if u == 158] == (
                [] if mode == "source held" else [(158, 155)]
            )
    print(
        f"Level {level}: one issue, two incomparable receipts, one earliest joint report; all 22 controls checked."
    )


def embeddings():
    # Coordinates (time, x); append two zero spatial coordinates for 3+1D.
    def causal(a, b):
        return b[0] - a[0] >= abs(b[1] - a[1])

    for u, v, q, null in (
        ((1, 1), (2, 2), (3, 3), True),
        ((2, 1), (2, -1), (4, 0), False),
    ):
        p = (0, 0)
        assert all(causal(a, b) for a, b in ((p, u), (p, v), (u, q), (v, q)))
        assert (q[0] == abs(q[1])) == null
        assert (causal(u, v) or causal(v, u)) == null


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for level in (3, 4, 202):
        read(level)
    embeddings()
    geometry()
    print(
        "Physical distance five, via both interiors in either order at least seven, on every level 3 through 202."
    )
