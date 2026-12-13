"""Check ledger endpoints, all five inputs, and an independent detector calculation."""

import json
from pathlib import Path

import numpy as np

from ....reciprocal_seam.coupled.electric_audit import held_pointers
from ... import cell, delivery
from ...runner import check
from . import isolate_port as p


def test_held_charges_launch_arrival_return():
    chart, refs = p.reference()

    def verify(e, charges):
        div = {x: 0.0 for x in chart.owners}
        for (a, b), v in zip(chart.seams, e, strict=True):
            div[a] += v
            div[b] -= v
        for x, value in div.items():
            assert abs(value - charges.get(x, 0)) < 1e-12

    for i, qi in enumerate(cell.Q, 1):
        held = {
            x: cell.Q[k - 1]
            for x, k in zip(p.CHAIN[1:], cell.reference(i)[0], strict=True)
        }
        verify(refs[i - 1], held | {10: qi})
        for tip in (11, 13):
            hop = np.zeros(len(chart.seams))
            hop[chart.index[10, tip]] = 1
            e = refs[i - 1] - qi * hop
            verify(e, held | {tip: qi})
            for qk in cell.Q:
                verify(e + qk * hop, held | {10: qk, tip: qi - qk})


def test_independent_held_detector():
    chart, trials = delivery.operator_state_tables()
    blades = np.array([np.array(b, complex) for _, b in cell.probe_blades()])
    c = chart[30]
    raw = trials @ c
    _, refs = p.reference()
    for cosine in (2056 / 3045, 2 / 3):
        amplitude = p.pulse(cosine)[1]
        prob = abs(amplitude) ** 2
        delayed = amplitude * np.exp(-4j * p.CHI * np.sum(refs**2, axis=1))
        for turn in (raw, c.conj().T @ raw):
            for d in (delayed, np.full(5, amplitude)):
                expected = held_pointers(turn * d / np.sqrt(prob), blades)
                np.testing.assert_allclose(
                    delivery.detect(turn, d, blades),
                    prob * expected,
                    rtol=0,
                    atol=1e-13,
                )


def test_delivery_and_loss_of_label_coherence():
    record = p.read()
    check(record, json.loads(Path(p.__file__).with_suffix(".json").read_bytes()))
    source = json.loads(Path(p.__file__).with_name("isolate.json").read_bytes())
    for name, row in record["outputs"].items():
        centre = source[name]["visits"][-1]["centre"][0]
        assert abs(row["acceptance"] - (1 - centre - 1 / 16)) < 1e-13
        assert row["returned"]["rank"] == [9, 10, 12]
        assert row["copied"]["rank"] == [6, 6, 6]
        assert row["returned"]["joint_min"] > 0.0013
        assert row["phase_omitted"] > 0.005
        assert row["probabilities"] == 120 * 157 * 24 * 2
        assert row["joint_error"] < 5e-12
