"""Check calibration errors for both preparation menus. See FIT.md for optimality."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import isclose, sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CHECK = run_path(str(HERE / "check.py"))
Q = CHECK["Q"]
SIGNS = (-1, 1)


def six(seen):
    def polynomial(d):
        return 80 * d * d - 56 * d + 1

    lo, hi = F(18337, 10**6), F(18338, 10**6)
    assert polynomial(lo) > 0 > polynomial(hi)
    d = (7 - 2 * sqrt(11)) / 20
    assert lo < d < hi
    a, b = 0.25 - d, 0.75 - 2 * d
    assert isclose(a * a + b * b, 0.75**2) and isclose(
        0.25 - d, 2 * sqrt(d * (0.75 - d))
    )
    same = {0: (0.25, 0.25, 0), 4: (0.25, 0.25, 0), 7: (0.5, -0.5, 0)}
    split = {0: (0.75, a, b), 4: (0.75, a, -b), 7: (0.5, -2 * a, 0)}
    detector = {
        1: [(1, 0), (0, 0), (0, 0), (-1, 0)],
        -1: [
            (0, 1),
            (-1 / (8 * a), -3 / (8 * b)),
            (-1 / (8 * a), -3 / (8 * b)),
            (1, 0),
        ],
    }
    for block in same, split:
        assert block[0][0] == block[4][0]
        assert all(sum(row[i] for row in block.values()) == 0 for i in (1, 2))
    for axis, s in product((0, 4, 7), SIGNS):
        keys = list(Q["enroll"](axis, s < 0))
        assert len(keys) == 32 and same[axis][0] + split[axis][0] == 1
        for q in range(4):
            target = Counter(seen[k + (q,)] for k in keys)
            for c, block in ((1, same), (-1, split)):
                weight, x, z = block[axis]
                h, k = detector[c][q]
                assert x * x + z * z <= weight**2 + 1e-14 and h * h + k * k <= 1
                # Draw the two fair orientations and report the chosen product.
                err = 0
                for i, j, u in product(SIGNS, repeat=3):
                    p = (weight + i * j * u * s * (x * h + z * k)) / 8
                    assert p >= -1e-14
                    err += abs(p - target[i, j, u, c * u] / 32) / 2
                expect = d if c == -1 and (q == 3 or (q == 0 and axis != 7)) else 0
                if q == 3 and axis != 7:
                    expect /= 2
                assert abs(err - expect) < 1e-14
    # Independent columns: common-sector masses on Z and N differ.
    # Delta_Z and Delta_M differ by a reversal on split outcomes.
    # These four columns already span the six using the two identities.
    print("Six poles, worst TV", d)


def all_inputs(seen):
    p = (1 + 1 / sqrt(2)) / 2
    d = (5 - 2 * sqrt(2)) / 8
    assert isclose(1 - p * p, d)
    for v, t in product(range(8), repeat=2):
        x = (seen[v, t, 0][0], seen[v, t, 1][0])
        y = (seen[v, t, 0][1], seen[v, t, 2][1])
        for q in range(4):
            a, b, u, w = seen[v, t, q]
            # Trace against X or Z in the two independent qubits.
            predicted = {
                (i, j, u, w): (1 + i * x[q & 1] / sqrt(2))
                * (1 + j * y[q >> 1] / sqrt(2))
                / 4
                for i, j in product(SIGNS, repeat=2)
            }
            assert all(r >= 0 for r in predicted.values())
            assert isclose(sum(predicted.values()), 1)
            assert isclose(1 - predicted[a, b, u, w], d)
    print("All instructions, worst TV", d)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    from gzip import decompress
    from hashlib import sha256
    import json

    def read(path):
        return json.loads(decompress(path.read_bytes()))

    labs = read(HERE.parents[2] / "books.json.gz")
    panels = []
    for name in ("full4", "choices5", "choices6"):
        _, date, digest = CHECK["CASES"][name]
        raw = decompress((HERE / (name + ".json.gz")).read_bytes())
        assert sha256(raw).hexdigest() == digest
        lab = json.loads(raw)
        cells = labs[int(name[-1]) - 4]["cells"]
        panel = {}
        for v, t, q in product(range(8), range(8), range(4)):
            out = lab["rows"][f"{v}{t}0{q}"]
            ports = [
                bytes.fromhex(out["words"][str(u)])
                for _, u in CHECK["payees"](cells, q)
            ]
            panel[v, t, q] = CHECK["detect"](ports, out["front"], date)
        panels.append(panel)
    assert panels[0] == panels[1] == panels[2]
    six(panels[0])
    all_inputs(panels[0])
