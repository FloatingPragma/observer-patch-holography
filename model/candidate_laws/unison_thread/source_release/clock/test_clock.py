"""Audit the preparation, the identity of the hand and the discrete power calculation."""

from functools import reduce
import json
import numpy as np
import pytest

from ....unison_loom import connection
from ....unison_spindle import law as spindle
from . import read, run


@pytest.fixture(scope="module")
def result():
    return json.loads((run.HERE / "report.json").read_bytes())


def test_all_deliveries(result):
    doc = read.report()
    assert doc["manifest"] == result["manifest"]
    assert doc["spheres"] == 96 and len(doc["triples"]) == 32
    assert (
        doc["positive"] == 6
        and doc["blank_positive"] == 5
        and doc["different_signs"] == 3
    )
    assert max(doc["errors"].values()) < 1e-11
    assert doc["source_shift"] == pytest.approx(result["source_shift"], abs=1e-11)
    for v, w in zip(doc["triples"], result["triples"], strict=True):
        np.testing.assert_allclose(
            v.pop("probability"), w["probability"], atol=1e-12, rtol=0
        )
        assert v == {k: w[k] for k in v}
        assert v["signs"][0] == v["signs"][2]
        assert v["rank"] == [3, 1, 3]
    for k, d in doc["rivals"].items():
        assert d == pytest.approx(result["rivals"][k], abs=1e-11, rel=0)


def test_bins_and_lineage(result):
    # Recompute detector centers for the bin check only. No hidden state
    # or recovered angle from a different trial enters the hand forecast.
    layout, edges, *_ = read.geometry()
    expected = {(v["seed"], v["q"]): v for v in result["triples"]}
    for (seed, q, s), (info, tape, sign) in run.load():
        mesh = connection.Mesh(info)
        np.testing.assert_array_equal(mesh.ends, layout.pair)
        turns = spindle.Spindle.turns(layout, tape["lo"][0], tape["hi"][0])
        cur = np.zeros(len(layout.pair))
        cur[edges[0, 4]] = s
        before, e = mesh.step(turns, np.zeros_like(turns), cur)
        _, e = mesh.step(before, e, np.zeros_like(cur))
        errors = tape["close"][1] - connection.central(e)
        for h, charge in ((12, q), (13, -q)):
            for j in info["neighbors"][h]:
                target = {8: 1, 15: 2, 16: -1}[j] if h == 12 else 3 if j == 15 else -1
                noise = (
                    charge * (1 if h < j else -1) * errors[edges[min(h, j), max(h, j)]]
                )
                assert abs(noise - target) < 0.01

        w = run.s.reader.sphere._codes(info)[12].reshape(3, 3)
        assert not np.isin(w, [12, 28, 52, 68]).any()
        np.testing.assert_array_equal(w[-1], [22 if q < 0 else 58, 40, 40])
        assert sign[-1, 12] == expected[seed, q]["signs"][s + 1]

        # Reverse the actual sequence from the detector to the initial reset.
        start = np.array([1.0, 0, 0, 1.0, 0], complex) / np.sqrt(2)
        detector = start.copy()
        for t in (2, 1, 0):
            pulses = spindle.Spindle.turns(layout, tape["lo"][t], tape["hi"][t])
            for peer in reversed(tape["lab"][t, 12]):
                pulse = pulses[edges[min(12, peer), max(12, peer)]]
                detector = (pulse if peer < 12 else pulse.conj().T) @ detector
            detector = spindle.STEP.conj().T @ detector
        assert abs(np.vdot(detector, start)) ** 2 == pytest.approx(
            expected[seed, q]["probability"][0], abs=1e-12
        )


def test_exact_size_power_and_tail(result):
    # Build the product distribution a factor at a time in log space.
    selected = [result["triples"][2 * i + (i % 4) // 2] for i in range(16)]
    obs = np.array([r["signs"][2 * (i % 2)] > 0 for i, r in enumerate(selected)])
    p = np.array([r["probability"] for r in selected])

    def likelihood(r):
        return reduce(np.add.outer, [np.log([1 - v, v]) for v in r]).reshape(-1)

    native = likelihood(p[:, 0])
    for i, rate in ((1, "0.0"), (2, "0.8")):
        null = likelihood(p[:, i])
        statistic = native - null
        observed = np.where(obs, p[:, 0] / p[:, i], (1 - p[:, 0]) / (1 - p[:, i]))
        value = np.log(observed).sum()
        audit = result["rivals"][rate]
        assert value == pytest.approx(audit["log_lr"], abs=1e-12)
        assert np.exp(null[statistic >= value - 1e-10]).sum() == pytest.approx(
            audit["tail"], abs=1e-11
        )
        order = statistic.argsort()[::-1]
        assert np.min(np.abs(np.diff(statistic[order]))) > 1e-12
        reject = order[np.exp(null[order]).cumsum() <= 0.025]
        assert np.exp(null[reject]).sum() == pytest.approx(audit["size"], abs=1e-11)
        assert np.exp(native[reject]).sum() == pytest.approx(audit["power"], abs=1e-11)


def test_mismatched_path_rejected():
    setting, records = next(run.load())
    records[1]["lab"][2, 12] = records[1]["lab"][2, 12, ::-1]
    with pytest.raises((AssertionError, ValueError)):
        read.measures(setting, records)
