"""Recover external losses from two local record series without a boundary menu."""

from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
SINGLE = run_path(str(HERE / "read.py"))
SOLVE = SINGLE["PARENT"]["solve"]
DESIGN = [[F(p.count(j)) for j in range(6)] for p in SINGLE["PAIRS"]]


def recover(exposures):
    """Each named receiver supplies its six measured mixture readings per copy."""
    rows = {i: SOLVE(DESIGN, data) for i, data in exposures.items()}
    i, k = rows
    curvature = {
        u: [v[(j - 1) % 6] + v[(j + 1) % 6] - 2 * v[j] for j in range(6)]
        for u, v in rows.items()
    }
    ci, ck = curvature[i], curvature[k]
    # Away from both sources the two columns estimate the very same loss.
    remote = [j for j in range(6) if j not in rows]
    equations = [[ck[j], -ci[j]] for j in remote]
    rhs = [ck[j] * rows[i][j] - ci[j] * rows[k][j] for j in remote]
    m, n = next(
        (m, n)
        for m, n in combinations(range(4), 2)
        if equations[m][0] * equations[n][1] != equations[n][0] * equations[m][1]
    )
    origin = dict(
        zip((i, k), SOLVE([equations[m], equations[n]], [rhs[m], rhs[n]]), strict=True)
    )
    assert all(
        a * origin[i] + b * origin[k] == y
        for (a, b), y in zip(equations, rhs, strict=True)
    )
    loss = []
    for j in range(6):
        estimates = {
            curvature[u][j] / (row[j] - origin[u]) for u, row in rows.items() if u != j
        }
        assert len(estimates) == 1
        loss.append(estimates.pop())
    gain = {
        u: loss[u] * (row[u] - origin[u]) - curvature[u][u] for u, row in rows.items()
    }
    assert all(v > 0 for v in gain.values())
    return loss, origin, gain


def audit():
    # Instrument challenge in units of reported response per original grant.
    gains = [2, 3, 5, 7, 11, 13]
    zeros = [-5, 3, 1, 9, 42, -3]
    total = 0
    withheld = 0
    held = None
    for archive in ("books", "held"):
        d = json.loads(gzip.decompress((HERE / f"{archive}.json.gz").read_bytes()))
        for name, (_, dose) in d["settings"].items():
            for backwards in (False, True):
                cuts = SINGLE["counts"](d, name, backwards)
                readings = {
                    i: [F(row[1][i], dose) * gains[i] + 5 * zeros[i] for row in cuts]
                    for i in range(6)
                }
                for stations in combinations(range(6), 2):
                    measured, origin, gain = recover({u: readings[u] for u in stations})
                    # Score only after solving. These held exterior tickets and
                    # the instrument constants never enter the reconstruction.
                    for _, outward, returned in cuts:
                        for j, value in enumerate(measured):
                            assert outward[j] > 0 and value == 1 - F(
                                returned[j], outward[j]
                            )
                    assert all(
                        (gain[u], origin[u]) == (gains[u], zeros[u]) for u in stations
                    )
                    # Forecast the other observers. Each can set its own affine
                    # unit on two readings before revealing its other four.
                    operator = [
                        [
                            2 + measured[j] if j == k else -int((j - k) % 6 in (1, 5))
                            for k in range(6)
                        ]
                        for j in range(6)
                    ]
                    columns = [SOLVE(operator, funding) for funding in DESIGN]
                    for u in readings.keys() - set(stations):
                        prediction = [column[u] for column in columns]
                        ref = next(
                            h for h in range(1, 6) if prediction[h] != prediction[0]
                        )
                        actual = readings[u]
                        scale = (actual[ref] - actual[0]) / (
                            prediction[ref] - prediction[0]
                        )
                        assert scale > 0
                        for h in set(range(6)) - {0, ref}:
                            assert actual[h] == actual[0] + scale * (
                                prediction[h] - prediction[0]
                            )
                            withheld += 1
                    total += 1
                if name == "alternating":
                    held = measured
    assert held == [F(2, 3), F(5, 8)] * 3 and total == 300
    assert withheld == 4800
    return held, total, withheld


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("Held outside losses and paired reconstructions:", audit())
