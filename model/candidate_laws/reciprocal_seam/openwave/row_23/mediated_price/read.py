"""Predict held work from single-record comparisons, without a simulator."""

import cmath
import json
import math
from pathlib import Path

HERE = Path(__file__).parent


def signed(counts):
    return sum(x * (1 if i in (0, 3) else -1) for i, x in enumerate(counts)) / sum(
        counts
    )


def phase(record):
    return complex(*((p - q) / (p + q) for p, q in record))


def decode(stage, bank, total, unit):
    # A, B and M in lexicographic order, rightmost index fastest.
    rates = stage["exchange18"]
    assert rates[0][1] == rates[4][1] and rates[1][1] == rates[5][1]
    assert all(r[1] == rates[i % 4][1] for i, r in enumerate(rates))
    beta = (rates[1][1] - rates[0][1]) / 18
    assert beta == 1
    z = [phase(x) for x in bank["one"]]
    assert max(abs(abs(x) - 1) for x in z) < 1e-10
    delta = -cmath.phase(z[2] / z[0])
    assert abs(z[1] - z[2]) < 1e-10 and abs(z[0] * z[3] - z[1] * z[2]) < 1e-10
    active = bank["arm"] == "turn"
    out = []
    for n, (ledger, hits) in enumerate(bank["records"]):
        assert all(abs(sum(v) - unit) <= 4 for v in ledger + hits)
        work = []
        for shift in [0, 2]:
            bills = []
            for counts in ledger:
                means = []
                for i in (shift, shift + 4):
                    sides = counts[i : i + 2]
                    assert abs(sum(sides) - unit / 4) <= 1
                    means.append(
                        sum(s * rates[i + j][1] for j, s in enumerate(sides))
                        / (18 * sum(sides))
                    )
                bills.append(means[1] - means[0])
            work.append(complex(bills[1], bills[0]) * (1 if not shift else -1))
        mean = sum(work) / 2
        want = [beta * (z[i + 2] ** n - z[i] ** n) / 2 if active else 0 for i in (0, 1)]
        error = max(abs(a - b) for a, b in zip(work, want))
        envelope = abs(mean) / beta
        single = abs(work[0]) / beta
        predicted = abs(math.sin(n * delta)) / 2 if active else 0
        one = abs(math.sin(n * delta / 2)) if active else 0
        score = sum(map(signed, hits))
        out.append(
            (
                error,
                max(abs(envelope - predicted), abs(single - one)),
                score,
                envelope,
                single,
                mean.imag,
                mean.real,
            )
        )
    assert len(out) == total + 1
    assert max(max(r[:2]) for r in out) < 1e-8
    if not active:
        assert max(r[2] for r in out) <= 1 + 1e-8
    samples = [5, 9, 15, 19, 38]
    return dict(
        arm=bank["arm"],
        kappa=bank["kappa"],
        delta=delta,
        half_predicted=math.pi / (6 * delta) if active else None,
        one_half_predicted=math.pi / (3 * delta) if active else None,
        one_half_first=next((i for i, r in enumerate(out) if r[4] >= 0.5), None),
        half_first=next((i for i, r in enumerate(out) if r[3] >= 0.25), None),
        max_error=max(max(r[:2]) for r in out),
        max_witness=max(r[2] for r in out),
        max_abs_work=max(r[3] for r in out),
        samples={str(i): [round(x, 10) for x in out[i][2:]] for i in samples},
    )


def compare(r):
    assert r["settings"] == ["XX", "YZ", "ZY"]
    out = []
    for case in r["runs"]:
        s = case["stage"]
        current = s["currents"]
        lengths = [
            sum(x != y for x, y in zip(current[0], current[i])) for i in (4, 2, 1)
        ]
        assert lengths[:2] == [2, 2]
        assert all(
            x == a or x == b for x, a, b in zip(current[0], current[4], current[2])
        )
        out.append(
            dict(
                mediator=s["seats"][2],
                radius=lengths[2] / 2,
                banks=[decode(s, b, r["total"], r["unit"]) for b in case["banks"]],
            )
        )
    return out


if __name__ == "__main__":
    print(
        json.dumps(compare(json.loads((HERE / "records.json").read_bytes())), indent=2)
    )
