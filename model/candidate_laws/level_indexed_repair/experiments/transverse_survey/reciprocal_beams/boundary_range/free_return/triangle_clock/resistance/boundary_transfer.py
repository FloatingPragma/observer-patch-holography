"""Forecast first-exit counts with measured work while every home forwards."""

from argparse import ArgumentParser
from fractions import Fraction as Q
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from read_resistance import DOSES, GATES, RING, SIX, load, site_books  # noqa: E402
from read_modes import IDENTITY, measure, mul  # noqa: E402
from read_held import check as read_held  # noqa: E402


def inv(matrix):
    a = [row + eye for row, eye in zip(matrix, IDENTITY, strict=True)]
    for j in range(6):
        pivot = next(i for i in range(j, 6) if a[i][j])
        a[j], a[pivot] = a[pivot], a[j]
        row = [v / a[j][j] for v in a[j]]
        for i in range(6):
            if i != j:
                a[i] = [v - a[i][j] * z for v, z in zip(a[i], row, strict=True)]
        a[j] = row
    out = [r[6:] for r in a]
    assert mul(matrix, out) == IDENTITY == mul(out, matrix)
    return out


def block(acquired, inside, amount):
    out = []
    for h in inside:
        row = []
        for s in GATES:
            ports = acquired[str(s)][str(amount)]["clockPorts"][str(h)]
            credits = sum(ports[3:])
            issues = sum(ports[:3])
            assert issues == credits + amount * (s == h)
            row.append(Q(issues, 3 * amount))
        out.append(row)
    return out


def counts(native, sites):
    table = []
    for g, h in zip(GATES, RING, strict=True):
        hits, paid, _ = measure(sites, native[f"gate/{g}"])
        assert sum(hits) == paid[g, h] == 40
        table.append(hits)
    return table


def differences(a, b):
    return [
        [x - y for x, y in zip(u, v, strict=True)] for u, v in zip(a, b, strict=True)
    ]


def max_entry(a):
    return max(abs(v) for r in a for v in r)


def rounded_counts(a):
    return [[round(40 * x) for x in row] for row in a]


def correct_cells(a, b):
    return sum(v == 0 for row in differences(a, b) for v in row)


def run():
    work = load(HERE / "panel-books.json.gz")
    first = load(SIX / "books.json.gz")
    # Independent cold receiver books from two more openings with active launch at 13.
    held = read_held()["openings"]
    held_rows = [
        s["open40"]["counts"]
        for batch in held.values()
        for s in batch["placements"].values()
    ]
    assert len(held_rows) == 32
    operator = [
        [Q(3 * (i == j) - ((i - j) % 6 in (1, 5))) for j in range(6)] for i in range(6)
    ]
    ideal = inv(operator)
    assert all(min(row) > 0 and sum(row) == 1 for row in ideal)
    result = {}
    for amount in DOSES:
        records = {}
        for key, arms in work.items():
            seed, mask = map(int, key.split("/"))
            inside = block(arms, RING, amount)
            outside = block(arms, GATES, amount)
            gain = inv(outside)
            inferred = mul(inside, gain)
            # All six columns use ONLY ordinary forwarded grants from the outside.
            reference = counts(first[key], site_books(seed, mask))
            assert [[Q(x, 40) for x in row] for row in reference] == ideal
            error = differences(inferred, ideal)
            residual = differences(mul(operator, inside), outside)
            assert max_entry(residual) <= Q(2, amount)
            assert error == mul(mul(ideal, residual), gain)
            by_column = [
                Q(2, amount) * sum(abs(gain[k][j]) for k in range(6)) for j in range(6)
            ]
            assert all(abs(row[j]) <= by_column[j] for row in error for j in range(6))
            blind = [[v / sum(row) for v in row] for row in inside]
            pred = rounded_counts(inferred)
            matched = correct_cells(pred, reference)
            uncertainty = [[abs(x) for x in row] for row in mul(residual, gain)]
            # Contraction by the positive row-stochastic ring map gives a
            # tighter certificate using the actual signed conservation residual.
            local_bound = max_entry(uncertainty)
            assert max_entry(error) <= local_bound
            records[key] = dict(
                correctOf36=matched,
                totalNormalizedControlOf36=correct_cells(
                    rounded_counts(blind), reference
                ),
                firstRowAt13=pred[0],
                heldAt13Of32=sum(pred[0] == r for r in held_rows),
                maximumEntryError=float(max_entry(error)),
                inverseOutsideMaxColumnSum=float(max(by_column) * amount / 2),
                generalErrorBound=float(max(by_column)),
                measuredResidualBound=float(local_bound),
                allCountsCertifiedByBound=local_bound * 40 < Q(1, 2),
                minEntry=float(min(x for row in inferred for x in row)),
                largestRowMassError=float(max(abs(sum(row) - 1) for row in inferred)),
            )
        result[amount] = records
    for row in held_rows:
        assert row == [int(40 * q) for q in ideal[0]]
    return dict(
        calibratedFrom=list(GATES),
        predictedAt=list(RING),
        fortyFirstExitsAtLimit=[[int(40 * x) for x in row] for row in ideal],
        comparison=result,
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    raw = json.dumps(run(), indent=2) + "\n"
    path = HERE / "boundary-readings.json"
    if args.record:
        path.write_text(raw)
    assert raw == path.read_text()
    print(
        "Calibrated forwarding responses replay against 192 gate launches and 32 held records at 13."
    )
