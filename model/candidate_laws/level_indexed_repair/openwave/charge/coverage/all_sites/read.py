"""Check local substitutions, their held probes, and the rank and error margin."""

import argparse
from collections import Counter
from fractions import Fraction
import gzip
import json
from pathlib import Path
import runpy


HERE = Path(__file__).resolve().parent
EARLIER = runpy.run_path(str(HERE.parent / "read.py"))


def inverse_norm(relations):
    # Fix q_0 at one electron-unit candidate. Gauss-Jordan reduction on
    # the other columns both certifies full rank and gives the error budget.
    n = len(relations)
    matrix = [[Fraction(v) for v in row[1:]] for row in relations]
    for i, row in enumerate(matrix):
        row.extend(Fraction(i == j) for j in range(n))
    for col in range(n):
        pivot = next(i for i in range(col, n) if matrix[i][col])
        matrix[col], matrix[pivot] = matrix[pivot], matrix[col]
        matrix[col] = [v / matrix[col][col] for v in matrix[col]]
        for i, row in enumerate(matrix):
            if i != col and row[col]:
                factor = row[col]
                matrix[i] = [x - factor * y for x, y in zip(row, matrix[col])]
    assert all(row[j] == (i == j) for i, row in enumerate(matrix) for j in range(n))
    return max(sum(abs(v) for v in row[n:]) for row in matrix)


def analyze():
    start, near, priority = EARLIER["MODEL"]["survey"]()
    n = len(near)
    degrees = [sum(v >= n for v in ns) for ns in near]
    anchor = next(i for i, d in enumerate(degrees) if d)
    rows = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    assert set(rows) == {str(u) for u in range(n) if u != anchor}
    relations = []
    results = Counter()
    example = None
    for key in sorted(rows, key=int):
        u = int(key)
        programs = rows[key]
        assert set(programs) == {"turn", "neighbours", "changed"}
        delta = [0] * n
        snapshots = {}
        for name, arm in programs.items():
            grants = arm["grants"]
            hands = list(start)
            tapes = EARLIER["check_window"](arm["prep"], grants, near, priority, hands)
            hold = [
                1
                + grants.count(j)
                + sum(op >= 3 for op in tape)
                - sum(op < 3 for op in tape)
                for j, tape in enumerate(tapes)
            ]
            assert hold == [1] * n
            outlets = [
                sum(op < 3 and near[j][op] >= n for op in tape)
                for j, tape in enumerate(tapes)
            ]
            assert sum(outlets) == len(grants)
            cut = (tuple(hands), sum(outlets))
            next_word = EARLIER["check_window"](
                arm["probe"], [u], near, priority, hands
            )
            snapshots[name] = (cut, next_word, outlets, tapes)
        left, right, changed = (
            snapshots[tag] for tag in ("turn", "neighbours", "changed")
        )
        assert left[:2] == right[:2]
        results["matchedHeldWindows"] += 1
        results["differentOutletVectors"] += int(left[2] != right[2])
        results["differentPreparationWords"] += int(left[3] != right[3])
        results["alteredControlChangesReadyDoors"] += int(right[0] != changed[0])
        results["alteredControlChangesHeldProbe"] += int(right[1] != changed[1])
        if example is None and right[2] != left[2] and right[1] != changed[1]:
            example = dict(
                station=u,
                grantA=programs["turn"]["grants"],
                grantB=programs["neighbours"]["grants"],
                changed=programs["changed"]["grants"],
                exitsA=left[2],
                exitsB=right[2],
                probePayments=[
                    sum(op < 3 for seq in case[1] for op in seq)
                    for case in (left, right, changed)
                ],
            )
        for j in programs["turn"]["grants"]:
            delta[j] += 1
        for j in programs["neighbours"]["grants"]:
            delta[j] -= 1

        def laplace(site):
            return [3 * int(site == v) - near[site].count(v) for v in range(n)]

        expected = laplace(u)
        if degrees[u]:
            expected = [
                degrees[anchor] * a - degrees[u] * b
                for a, b in zip(expected, laplace(anchor))
            ]
        assert delta == expected
        relations.append(delta)
    assert example
    assert len(relations) == n - 1 and all(sum(row) == 0 for row in relations)
    coefficient = inverse_norm(relations)
    return dict(
        results,
        workingSites=n,
        boundary=[i for i, d in enumerate(degrees) if d],
        rank=n - 1,
        worstAmplification=str(coefficient),
        halfThreshold=str(1 / (2 * coefficient)),
        example=example,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", action="store_true")
    if not __debug__:
        parser.error("Enable assertions")
    summary = analyze()
    raw = json.dumps(summary, indent=2) + "\n"
    out = HERE / "readings.json"
    if parser.parse_args().record:
        with out.open("x") as stream:
            stream.write(raw)
    assert out.read_text() == raw
    print({k: v for k, v in summary.items() if k != "example"})
    e = summary["example"]
    print(e["station"], e["grantA"], e["grantB"], e["probePayments"])
