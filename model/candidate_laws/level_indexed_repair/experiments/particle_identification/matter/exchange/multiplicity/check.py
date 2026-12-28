"""Read the finite timing menus and check the conditional exchange bounds."""

from collections import Counter, defaultdict
from fractions import Fraction as F
import gzip
from itertools import product
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.parents[2] / "photon/exchange"
decode = runpy.run_path(str(ARCHIVE / "read.py"))["decode"]
SETTINGS = ("42", "2", "15", "0")
HALF = F(1, 2)


def archive(name, held):
    with gzip.open(ARCHIVE / name) as stream:
        data = json.load(stream)
    doors = {int(k): v for k, v in data["doors"].items()}
    assert len(data["shots"]) == (20 if held else 64)
    if not held:
        assert data["detectors"] == [1301, 1311] and data["drain"] == 653
    counts = defaultdict(dict)
    for key, shot in data["shots"].items():
        setting, mode, *marks = key.split("/")
        marker = marks[0] if marks else "different"
        local, out, _ = decode(shot["books"], doors, 653)
        pair = mode not in ("A", "B")
        gates = Counter(rec["gate"] for rec in out)
        assert set(gates) <= {1301, 1311} and sum(gates.values()) == 1 + pair
        counts[mode, marker][setting] = (gates[1301], gates[1311])
        if mode in ("same", "apart"):
            first = next(rec for rec in local[1676] if not rec[0])
            assert first[3] == (2 if mode == "same" else 1)
        if mode == "clear":
            assert (
                shot["delay"]["priorCollections"] == 1
                and shot["delay"]["secondSourceEntry"] == 0
            )
    markers = ("different",) if held else ("blank", "same", "different", "swap")
    for mode in ("A", "B"):
        for marker in ("different",) if held else ("blank", "different"):
            assert [counts[mode, marker][s] for s in SETTINGS] == [(1, 0), (0, 1)] * 2
    row_sums = [sum(counts[k, "different"][s][0] for k in ("A", "B")) for s in SETTINGS]
    assert row_sums == [2, 0, 2, 0]
    assert all(F(abs(n - 1), 2) == HALF for n in row_sums)
    fractions = []
    expected = [(2, 0), (1, 1) if held else (0, 2), (1, 1), (1, 1)]
    for mode in ("same", "apart", "clear"):
        for marker in markers:
            rows = [counts[mode, marker][s] for s in SETTINGS]
            assert rows == expected
        fractions.append(F(rows.count((1, 1)), len(rows)))
    assert fractions[0] - fractions[2] == fractions[1] - fractions[2] == 0
    return fractions


def projector(i, n):
    return [[F(a == i == b) for b in range(n)] for a in range(n)]


def overlap(a, b):
    return sum(v * b[j][i] for i, row in enumerate(a) for j, v in enumerate(row))


def split(a, b, sign):
    # Evaluate the split effect on the product density in the port-labeled basis.
    n = len(a)
    value = (
        sum(
            (int(i == k and j == m) + sign * int(i == m and j == k)) * a[k][i] * b[m][j]
            for i, j, k, m in product(range(n), repeat=4)
        )
        * HALF
    )
    assert value == HALF * (1 + sign * overlap(a, b))
    return value


def examples():
    three = [projector(i, 3) for i in range(3)]
    rho = [[F(i == j, 3) for j in range(3)] for i in range(3)]
    plus = [[HALF, HALF, 0], [HALF, HALF, 0], [0, 0, 0]]
    for a, b in product([*three, rho, plus], repeat=2):
        paired = split(a, b, 1)
        assert paired + split(a, b, -1) == 1
        delta = [[x - y for x, y in zip(r, s)] for r, s in zip(a, b)]
        assert overlap(delta, delta) == 2 * (
            split(a, a, 1) + split(b, b, 1) - 2 * paired
        )
    mean = sum(split(a, b, 1) for a, b in product(three, repeat=2)) / 9
    assert mean == split(rho, rho, 1) == F(2, 3)
    assert 1 / (2 * mean - 1) == 3 and split(rho, rho, -1) == F(1, 3)
    # Two equal marginals I/2, joint state (|01>-|10>)/sqrt(2).
    bell = {(0, 1): 1, (1, 0): -1}
    swap = sum(v * bell[j, i] for (i, j), v in bell.items()) * HALF
    marginals = [
        {
            i: sum(v * v * HALF for ij, v in bell.items() if ij[port] == i)
            for i in range(2)
        }
        for port in range(2)
    ]
    assert marginals == [{0: HALF, 1: HALF}] * 2 and swap == -1
    # At the boundary of the dimension witness d=2 is compatible.
    assert 2 * (mean - HALF + F(1, 12)) == HALF
    # The worst contaminant always splits. Half a contaminated sample is
    # necessary and sufficient to take a 1/2 baseline to 3/4 at zero error.
    assert (F(3, 4) - HALF) / (1 - HALF) == HALF


if __name__ == "__main__":
    primary = archive("books.json.gz", False)
    changed = archive("held-books.json.gz", True)
    assert primary == [HALF] * 3 and changed == [F(3, 4)] * 3
    examples()
    print(
        "84 exposures: overlap, intermediate and cleared splits 1/2 at primary; 3/4 at changed door."
    )
    print(
        "Both timing excesses are zero. Conditional sign, mixedness and dimension bounds checked."
    )
