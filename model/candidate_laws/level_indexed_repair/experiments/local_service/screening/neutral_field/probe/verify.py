"""Verify the source and probe inventories and predict the addressed receipts from independent books."""

import argparse
import gzip
import json
from collections import Counter
from fractions import Fraction
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from read import contacts  # noqa: E402


def archive(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def inventory(doors):
    """RREF of the grounded three-neighbour equations over F3, in station order."""
    n = len(doors)
    rows = [[row.count(k) % 3 for k in range(n)] for row in doors]
    pivots = []
    for k in range(n):
        i = len(pivots)
        j = next((j for j in range(i, n) if rows[j][k]), None)
        if j is None:
            continue
        rows[i], rows[j] = rows[j], rows[i]
        rows[i] = [x * rows[i][k] % 3 for x in rows[i]]
        for j in range(n):
            if j != i:
                a = rows[j][k]
                rows[j] = [(x - a * y) % 3 for x, y in zip(rows[j], rows[i])]
        pivots.append(k)
    free = sorted(set(range(n)) - set(pivots))
    basis = {}
    for k in free:
        vec = [0] * (n + 1)
        vec[k] = 1
        for i, u in enumerate(pivots):
            vec[u] = -rows[i][k] % 3
        assert all(sum(vec[v] for v in row) % 3 == 0 for row in doors)
        assert (vec[22] + vec[28]) % 3 == (vec[26] + vec[30]) % 3 == 0
        basis[k] = vec
    assert 28 in free and 30 in free
    q = [(x + y) % 3 for x, y in zip(basis[28], basis[30])]
    offsets = [
        [0, (q[u] - q[a]) % 3, (2 * q[u] - q[a] - q[b]) % 3]
        for u, (a, b, _) in enumerate(doors)
    ]
    for u, sides in enumerate(doors):
        for j, v in enumerate(sides):
            assert (offsets[u][(j + 1) % 3] - offsets[u][j] + q[v] - q[u]) % 3 == 0
    return free, q, offsets


def remainder(doors, initial, deposits):
    """Each of at most two units follows verified opening doors to collection."""
    hands = initial.copy()
    paid = Counter()
    for u in deposits:
        while u < len(doors):
            j = hands[u]
            v = doors[u][j]
            hands[u] = (j + 1) % 3
            paid[u, j] += 1
            u = v
    return paid


def signed(x):
    return (x + 1) % 3 - 1


def read(seed, calib):
    original = archive(HERE.parents[1] / f"books-{seed}.json.gz")
    doors, priority, initial = (
        original[k] for k in ("neighbours", "receivers", "initialHands")
    )
    assert doors == calib["doors"]
    free, q, offsets = inventory(doors)
    coupons = archive(HERE / f"books-{seed}.json.gz")
    measured = {}
    assays = {}
    addressed = {}
    residuals = {}
    keys = [(0, 0, 0), (0, 0, 26), (0, 0, 30)]
    for s in (22, 28):
        keys.append((s, 2160, 0))
        keys.extend((s, dose, p) for dose in (1, 2161) for p in (0, 26, 30))
    assert set(coupons) == {f"{s}/{dose}/{p}" for s, dose, p in keys}
    for s, dose, p in keys:
        key = f"{s}/{dose}/{p}"
        book = coupons[key]
        after = initial.copy()
        counts = contacts(book["words"], doors, priority, after)
        for u, row in enumerate(counts):
            assert (
                original["openingCredits"][u] + sum(row[3:])
                == book["closingCredits"][u]
            )
            assert (
                original["openingDebits"][u] + sum(row[:3]) == book["closingDebits"][u]
            )
            assert sum(row[:3]) - sum(row[3:]) == (dose if u == s else 0) + (
                1 if u == p and p else 0
            )
        # Only the pooled opening and closing ready-door phases enter this reading.
        assay = signed(
            sum(
                offsets[u][a] - offsets[u][b]
                for u, (a, b) in enumerate(zip(after, initial))
            )
        )
        assert assay == signed(q[s] * dose + (q[p] if p else 0))
        assays[key] = assay
        measured[s, dose, p] = {
            (u, j): row[j] for u, row in enumerate(counts) for j in range(3)
        }
        if dose == 2160:
            assert (
                all(row[0] == row[1] == row[2] for row in counts) and initial == after
            )
        funds = ([s] if dose % 2160 else []) + ([p] if p else [])
        small = remainder(doors, initial, funds)
        if dose <= 1:
            assert all(
                count == small[edge] for edge, count in measured[s, dose, p].items()
            )
        if dose == 2161:
            full = measured[s, 2160, 0]
            assert all(
                count == full[edge] + small[edge]
                for edge, count in measured[s, dose, p].items()
            )
            if p:
                observed = {
                    edge: count
                    - measured[s, dose, 0][edge]
                    - measured[0, 0, p][edge]
                    + measured[0, 0, 0][edge]
                    for edge, count in measured[s, dose, p].items()
                }
                s_only, p_only = (remainder(doors, initial, [x]) for x in (s, p))
                assert all(
                    v == small[edge] - s_only[edge] - p_only[edge]
                    for edge, v in observed.items()
                )
                residuals[s, p] = observed
            addressed[key] = {}
            for u, v in ((2, 7), (0, 11)):
                j = doors[u].index(v)
                predicted = calib["gain"][u, s] + small[u, j]
                recorded = counts[v][3 + priority[v].index(u)]
                assert predicted == recorded
                addressed[key][str(v)] = {
                    "issuer": u,
                    "prediction": int(predicted),
                    "receiptCount": recorded,
                    "creditWindow": [
                        original["openingCredits"][v],
                        book["closingCredits"][v],
                    ],
                    "sourceOnly": measured[s, dose, 0][u, j],
                    "probeOnly": measured[0, 0, p][u, j] if p else 0,
                    "interaction": residuals[s, p][u, j] if p else 0,
                }
    edges = [
        (u, j)
        for u in range(len(doors))
        for j, v in enumerate(doors[u])
        if v < len(doors)
    ]
    changing = [
        edge for edge in edges if len({v[edge] for v in residuals.values()}) > 1
    ]
    reversed_probe = {
        str(s): sum(residuals[s, 26][e] != residuals[s, 30][e] for e in edges)
        for s in (22, 28)
    }
    interaction_change = {
        e: residuals[22, 26][e]
        - residuals[22, 30][e]
        - residuals[28, 26][e]
        + residuals[28, 30][e]
        for e in edges
    }
    return {
        "freeInventoryCoordinates": free,
        "assays": assays,
        "heldReceipts": addressed,
        "workingDirectedDoors": len(edges),
        "workingDoorsWithSettingDependentInteraction": len(changing),
        "workingDoorsAffectedByProbeReversalAtSource": reversed_probe,
        "doorsWithNonzeroDifferenceAcrossBothReversals": {
            f"{u}/{doors[u][j]}": value
            for (u, j), value in interaction_change.items()
            if value
        },
        "interactionNonzeroWorkingDoors": {
            f"{s}/{p}": sum(r[e] != 0 for e in edges) for (s, p), r in residuals.items()
        },
    }


def calibration():
    original = archive(HERE.parents[1] / "books-1879.json.gz")
    exchanged = archive(HERE.parent / "books-1879.json.gz")
    doors, priority, hands = (
        original[k] for k in ("neighbours", "receivers", "initialHands")
    )
    gain = {}
    for issuer, words, grant in (
        (0, original["calibration"]["0"], 162),
        (2, exchanged["2/6480"]["words"], 6480),
    ):
        counts = contacts(words, doors, priority, hands.copy())
        assert all(r[0] == r[1] == r[2] for r in counts)
        for s in (22, 28):
            result = Fraction(counts[s][0] * 2160, grant)
            assert result.denominator == 1
            gain[issuer, s] = int(result)
    return {"doors": doors, "gain": gain}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    calib = calibration()
    report = {str(s): read(s, calib) for s in (1879, 1901)}
    report["calibrated2160UnitTaskCounts"] = {
        f"{u}/{s}": v for (u, s), v in calib["gain"].items()
    }
    serialized = json.dumps(report, indent=2) + "\n"
    path = HERE / "readings.json"
    if args.record:
        path.write_text(serialized)
    assert path.read_text() == serialized
    print(
        "Verified all 34 clearances, source and probe inventories and 24 addressed forecasts."
    )
