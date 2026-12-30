"""Check possible subdivisions of every grounded Level 5 ternary phase character."""

import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent
LOCAL = run_path(str(SOURCE / "read.py"))


def chart():
    weights = LOCAL["METER"]["weights"]()
    contacts = LOCAL["contacts"]
    near = {
        u: tuple(v // 2 for v in contacts(2 * u) if v // 2 in weights) for u in weights
    }
    assert all(u in near[v] for u, ns in near.items() for v in ns)
    return weights, near


def neighbours(near, values):
    return {u: sum(values[v] for v in ns) for u, ns in near.items()}


def closing(books, weights):
    """Compare each observer's opening and closing ready doors. No donor argument."""
    value = 0
    for name, (opening, _, _, raw) in books.items():
        u = int(name)
        payments = [x % 8 for x in bytes.fromhex(raw) if x % 8 < 3]
        assert all(slot == (opening + k) % 3 for k, slot in enumerate(payments))
        payees = LOCAL["contacts"](u)
        assert (3 * weights[u] - sum(weights.get(v, 0) for v in payees)) % 9 == 0
        for k in range(len(payments) % 3):
            v = payees[(opening + k) % 3]
            value += weights[u] - weights.get(v, 0)
    return value % 9


def main():
    q, near = chart()
    aq = neighbours(near, q)
    assert all(n % 3 == 0 for n in aq.values())
    norm = sum(x * x for x in q.values())
    cross = sum(q[u] * (aq[u] // 3) for u in q)
    assert (norm, cross) == (33749, 20182)
    surviving = [
        (a, b)
        for a, b in product(range(3), repeat=2)
        if (a * norm - b * cross) % 3 == (b * norm - a * cross) % 3 == 0
    ]
    assert surviving == [(0, 0), (1, 2), (2, 1)]

    digits = gzip.decompress((HERE / "ninths.gz").read_bytes())
    t = dict(zip(sorted(q), digits, strict=True))
    assert t[0] == 1 and max(t.values()) < 9 and all(t[u] % 3 == q[u] for u in q)
    at = neighbours(near, t)
    residual = {u: 3 * t[u] + at[u] for u in q}
    assert all(x % 9 == 0 for x in residual.values())
    next_obstruction = sum(q[u] * (-x // 9) for u, x in residual.items()) % 3
    assert next_obstruction == 1

    packet = json.loads(gzip.decompress((SOURCE / "books.json.gz").read_bytes()))
    assert packet["blank"] == 0 and packet["opening_issues"] == 83561081
    arms = packet["arms"]
    donors = LOCAL["METER"]["donors"](q)
    assert arms.keys() == donors.keys()
    for name, arm in arms.items():
        path, dates = LOCAL["flight"](arm, q)[:2]
        assert path[0] == donors[name] and len(dates) == arm["issues"]

    # Every correction is three times one of the existing independent ternary meters.
    # The final bank restores all working holdings, so only the changed doors contribute.
    projections = []
    for a, b in product(range(3), repeat=2):
        w = {2 * u: (t[u] + 3 * a * q[u]) % 9 for u in q}
        w.update({2 * u + 1: (-t[u] + 3 * b * q[u]) % 9 for u in q})
        outcomes = {name: closing(arm["books"], w) for name, arm in arms.items()}
        assert all(outcomes[name] == w[u] for name, u in donors.items())
        unit = outcomes["original"]
        assert unit in (1, 4, 7)
        assert outcomes["same"] == unit and (outcomes["opposite"] + unit) % 9 == 0
        assert outcomes["zero"] == 3 and outcomes["mirror"] in (2, 5, 8)
        projections.append((unit, outcomes["mirror"]))
    assert len(set(projections)) == 9
    print("Ternary sign pairs admitting thirds:", surviving)
    print(
        "Normalized root at donors 0, 10, 4, 2, 1:", [t[0], t[5], t[2], t[1], -t[0] % 9]
    )
    print(
        "Every one of nine lifts gives 3/9 at donor 2; obstruction to redivision:",
        next_obstruction,
    )


if __name__ == "__main__":
    assert __debug__
    main()
