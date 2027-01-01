"""Recheck the local detector, exact gap test and three-click frequencies."""

from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
H = run_path(str(HERE / "held.py"))
C = H["READ"]


def triples():
    new = H["NEW"]
    raw = decompress(new["BOOK"].read_bytes())
    assert sha256(raw).hexdigest() == H["RAW"]
    data = json.loads(raw)
    setup = run_path(str(HERE.parent / "check.py"))["setup"](False)
    results = {}
    forecasts = {
        (q, a, b): C["return_chance"](a, q) * C["return_chance"](b, q)
        for q, a, b in product((2, 4), (80, 160), (80, 160))
    }
    for q in (2, 4):
        bits = [
            C["clicks"](book, setup, new["LENGTH"])[H["START"] - 1 :]
            for book in data[str(q)]
        ]
        starts = [(row, i) for row in bits for i, v in enumerate(row[:-320]) if v]
        assert len(bits) == 128 and len(starts) == {2: 6504, 4: 3241}[q]
        for a, b in product((80, 160), repeat=2):
            observed = sum(row[i + a] * row[i + a + b] for row, i in starts)
            results[q, a, b] = (observed, len(starts), forecasts[q, a, b])
        # The detector above never sees the list. Cross-check each bit afterwards.
        for j, row in enumerate(bits):
            assert row == C["forecast"](new["tickets"](q, j))
    assert tuple(v[0] for v in results.values()) == (11, 9, 13, 8, 0, 0, 0, 0)
    return results


def gap(q):
    # Independent path count. Before the last decision the phase must be 10,
    # since that decision must supply a unit and advance by 30 modulo 40.
    v = [1] + [0] * 39
    d = []
    for j in range(1, 1121):
        if j % 160 == 0:
            r = F(v[10], q**j)
            assert r == C["return_chance"](j, q)
            d.append(r - F(1, 40 * q))
        v = [(q - 1) * v[(i - 29) % 40] + v[(i - 30) % 40] for i in range(40)]
    assert all(x > y > 0 for x, y in zip(d, d[1:]))
    assert all(x * z > y * y for x, y, z in zip(d, d[1:], d[2:]))
    weights = (0, 4, -23, 25)
    value = sum(
        x * y * d[i + j] for i, x in enumerate(weights) for j, y in enumerate(weights)
    )
    assert value > 0 if q == 2 else value < 0
    return value


def main():
    C["certificate"](HERE.parent)
    scores = {q: gap(q) for q in (2, 4)}
    results = triples()
    for q, y in scores.items():
        print("Chance 1/", q, "gap score", float(y))
    for key, (hits, n, p) in results.items():
        print(key, hits, n, float(p * n))
    return scores, results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
