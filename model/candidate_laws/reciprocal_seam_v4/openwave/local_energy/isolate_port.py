"""Deliver one five-level word under the diagnostic action, then book the original detector."""

from hashlib import sha256
from pathlib import Path
import json

import numpy as np
from scipy.linalg import expm

from ....reciprocal_seam.electric import swap_term
from ... import cell, delivery
from ...research.free_records.box import cli
from ...source import check_chart
from ..joint_field.vacuum import CHI, G, modes

CHAIN = (10, 36, 39, 37, 78)


def reference():
    chart, _, inc, *_ = modes()
    row = []
    for i in cell.LABELS:
        _, flux = cell.reference(i)
        e = np.zeros(len(chart.seams))
        for a, b, f in zip(CHAIN[:-1], CHAIN[1:], flux, strict=True):
            e[chart.index[min(a, b), max(a, b)]] = f if a < b else -f
        # Common transverse launch, different static sector in each reference.
        y = e - inc @ np.linalg.lstsq(inc, e, rcond=None)[0]
        np.testing.assert_allclose(inc.T @ y, 0, atol=1e-12, rtol=0)
        row.append(y)
    return chart, np.array(row)


def pulse(c):
    # (10,0 quanta), (11,1), (13,1) with one stock.
    phase = np.diag([1, c - 1j * np.sqrt(1 - c * c), c - 1j * np.sqrt(1 - c * c)])
    a = np.array([1, 0, 0], complex)
    for tip in (1, 2, 1, 2):
        v = np.zeros((3, 3))
        v[0, tip] = v[tip, 0] = G
        a = phase @ expm(-1j * v) @ a
    return a


def read(mounted=False):
    info = check_chart(mounted)
    chart, ref = reference()
    via = Path(__file__).with_name("isolate.json").read_bytes()
    source = json.loads(via)
    assert info["manifest_sha256"] == source["manifest"]
    for label, q in enumerate(cell.Q, 1):
        leg = swap_term(label, 0, 0)
        assert leg.flux == -q
        for k, qk in enumerate(cell.Q, 1):
            back = swap_term(0, k, leg.flux)
            assert back.flux == qk - q
    charts, trials = delivery.operator_state_tables()
    table = delivery.parent()
    blades = np.array([np.array(b, complex) for _, b in cell.probe_blades()])
    raw = trials @ np.asarray(charts)[:, None]
    corrected = np.asarray(charts).conj().transpose(0, 2, 1)[:, None] @ raw
    prices = CHI * (ref * ref).sum(axis=1)
    output = {}
    for name, c in (("one_combination", 2056 / 3045), ("five_seams", 2 / 3)):
        a = pulse(c)
        p = float(abs(a[1]) ** 2)
        assert abs(1 - p - source[name]["visits"][-1]["centre"][0] - 1 / 16) < 1e-13
        arrival = a[1] * np.exp(-4j * prices)
        corrected_arrival = arrival * np.exp(4j * prices)
        # All charged arms share one address and one oscillator occupation after acceptance.
        joint = np.stack(
            [delivery.detect(t, corrected_arrival, blades) for t in (raw, corrected)],
            axis=-1,
        )
        delta = float(abs(joint - p * table).max())
        assert delta < 5e-12

        def panel(vec):
            return np.stack(
                [
                    delivery.detect(t[delivery.CHART], vec, blades)
                    for t in (raw, corrected)
                ],
                axis=-1,
            )

        marked = sum(panel(d) for d in np.diag(corrected_arrival))
        output[name] = dict(
            acceptance=p,
            no_arrival=1 - p,
            returned=delivery.strengths(joint[delivery.CHART]),
            copied=delivery.strengths(marked),
            joint_error=delta,
            probabilities=joint.size,
            phase_omitted=float(abs(panel(arrival) - joint[delivery.CHART]).max()),
        )
    return dict(
        manifest=source["manifest"],
        input=sha256(via).hexdigest(),
        reference=list(CHAIN),
        booked_table=delivery.TABLE_HASH,
        static_prices=prices.tolist(),
        chart=delivery.CHART,
        outputs=output,
    )


if __name__ == "__main__":
    cli(read, __file__)
