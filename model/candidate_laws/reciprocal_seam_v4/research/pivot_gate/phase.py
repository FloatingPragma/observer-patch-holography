"""One intervening electric phase. Read every launch, including misses."""

import argparse
from collections import defaultdict
import json

import numpy as np

from ...charts import booked_generators
from .detector import (
    cell,
    chart,
    circuit,
    delivery,
    detect,
    operator_state_tables,
    records,
    transfer,
    validate,
)


def propagate(g, active, held):
    """One phase update after the first outward pivot. No return filter."""
    stay = []
    arrived = []
    for i, h in zip(cell.LABELS, cell.reference_prices(), strict=True):
        start = validate(g, i)
        right = transfer(start)
        v = defaultdict(complex)
        for w, a in circuit(start).items():
            phase = np.exp(-1j * (active * (w.f**2 + w.g**2) + held * h) / 108)
            for dest, b in circuit(w).items():
                v[dest] += a * b * phase
        assert set(v) == {start, right}
        stay.append(v[start])
        arrived.append(v[right])
        # Receiver leaves vacancy alone. The return sends a missed input
        # to the right and a treated input to the left, on every trial.
        assert transfer(start).left == 0 and transfer(right).right == 0
    np.testing.assert_allclose(
        abs(np.array(stay)) ** 2 + abs(np.array(arrived)) ** 2,
        np.ones(5),
        atol=1e-13,
        rtol=0,
    )
    return np.array(stay), np.array(arrived)


def ranks(raw, corrected):
    sv = [
        np.linalg.svd(m, compute_uv=False)
        for m in (raw, corrected, np.hstack([raw, corrected]))
    ]
    return dict(
        rank=[int(np.sum(values > 1e-10)) for values in sv], joint_min=float(sv[-1][-1])
    )


def slopes(charts, generators, d, groups, blades):
    """Analytic derivative by polarization of the quadratic Born form."""
    c = charts[:, None]
    h = 1j * generators @ c
    inv = c.conj().transpose(0, 1, 3, 2)
    out = []
    for a, b in ((c, h), (inv @ c, inv @ h)):
        out.append(
            (detect((a + b) * d, groups, blades) - detect((a - b) * d, groups, blades))
            / 2
        )
    return out


def real_rank(operators):
    m = operators.reshape(12, -1)
    return int(np.linalg.matrix_rank(np.hstack([m.real, m.imag]), tol=1e-10))


def run(mounted=False):
    g, _ = chart(mounted)
    return compare(
        g,
        {
            "baseline": propagate(g, 0, 0),
            "active_only": propagate(g, 1, 0),
            "all_six": propagate(g, 1, 1),
        },
    )


def compare(g, cases):
    """Keep the receiver, booked whole return and every missed launch fixed."""
    groups = records(g)
    charts, turns = operator_state_tables()
    charts = np.asarray(charts)
    raw = turns @ charts[:, None]
    arms = (raw, charts.conj().transpose(0, 2, 1)[:, None] @ raw)
    blades = np.asarray([np.asarray(b, complex) for _, b in cell.probe_blades()])
    table = delivery.parent()
    h = booked_generators()
    assert np.max(abs(turns[1:25:2] - turns[2:25:2] - 1j * h)) < 1e-13
    c = delivery.CHART
    result = dict(table_sha256=delivery.TABLE_HASH, chart=c, port_rank=real_rank(h))
    for name, (stay, d) in cases.items():
        p = np.stack([detect(a * d, groups, blades) for a in arms], axis=-1)
        miss = float(np.mean(abs(stay) ** 2))
        assert p.min() >= -1e-13 and p.max() <= 1 - miss + 1e-13
        slope = slopes(charts, h, d, groups, blades)
        result[name] = dict(
            probabilities=p.size,
            arrival_by_input=list(map(float, abs(d) ** 2)),
            mean_arrival=1 - miss,
            miss=miss,
            pulled_generator_rank=real_rank(d.conj()[None, :, None] * h * d),
            largest_change=float(np.max(abs(p - table))),
            chart_change=float(np.max(abs(p[c] - table[c]))),
            signed=delivery.strengths(p[c]),
            chart_slopes=ranks(*(s[c] for s in slope)),
            pooled_slopes=ranks(*(s.transpose(1, 0, 2).reshape(12, -1) for s in slope)),
        )
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mounted", action="store_true")
    print(json.dumps(run(parser.parse_args().mounted), indent=2))
