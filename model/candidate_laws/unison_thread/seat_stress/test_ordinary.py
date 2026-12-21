"""Check the three ordinary receiver-0 predictions and their information boundary."""

import json
from math import log, sqrt

import numpy as np
import pytest

from model.candidate_laws.chime import ports, sphere
from model.candidate_laws.unison import versions
from model.candidate_laws.unison_loom import connection
from model.candidate_laws.unison_weave.law import setup
from model.candidate_laws.unison_thread import law, window
from model.candidate_laws.unison_thread.seat_stress import forecast, settle

pytestmark = pytest.mark.usefixtures("archive_arithmetic")


def from_prefix(geometry, opening, writes):
    """Consume one delivered write, then predict the next before requesting it."""
    mesh = connection.Mesh(geometry)
    port = setup(geometry)[3]
    rotation = np.expm1(1j * opening / sqrt(12))[:, None, None]
    initial = np.eye(5) + rotation * ports.P[port] + rotation.conj() * ports.Q[port]
    states = {
        k: (initial, np.zeros_like(initial))
        for k in ("full", "gradient", "reversed", "omit_last")
    }
    low, high = mesh.ends.T
    for label, (order, words) in enumerate(writes, 1):
        # Read from the higher endpoint, reversing its orientation. Use
        # the incident slot at the lower endpoint only for the last-slot test.
        slot = (order[high] == low[:, None]).argmax(axis=1)
        code = words[high, slot].astype(int)
        current = code // 27 - code // 3 % 3
        final = (slot == 2) & (order[low, 2] == high) & (label >= 2)
        # A central gradient gives endpoint phases that telescope on
        # closed loops. A zero kick is an independent check of that rival
        # on this instrument. It does not have the same endpoint charges.
        inputs = dict(
            full=current,
            gradient=np.zeros_like(current),
            reversed=-current,
            omit_last=np.where(final, 0, current),
        )
        result = {}
        for name, kick in inputs.items():
            link, electric = mesh.step(*states[name], kick)
            result[name] = connection.channels(mesh.loops(link))
            states[name] = link, electric
        yield result, np.count_nonzero(current), np.count_nonzero(current[final])


def audit(head, lab, opening):
    # No seed, last loads, final count or loop meters are arguments of
    # the streaming predictor. First produce the predictions on words
    # 1..23 only, then compare with the batch reader and withheld meters.
    geometry = {
        k: head[k] for k in ("level", "faces", "neighbors", "partners", "ballots")
    }
    words = sphere._codes(head).reshape(320, -1, 3).transpose(1, 0, 2)
    writes = zip(lab[:-1], words[:-1], strict=True)
    estimates = {}
    total = last = 0
    for one, gains, omitted in from_prefix(geometry, opening, writes):
        for key, y in one.items():
            estimates.setdefault(key, []).append(y)
        total += gains
        last += omitted
    pred = {key: np.stack(values) for key, values in estimates.items()}
    batch, n, m = forecast.predictions(head, lab, opening)
    assert (n, m) == (total, last)
    assert set(batch) == set(pred)
    for name, value in pred.items():
        np.testing.assert_allclose(value, batch[name], rtol=0, atol=1e-9)
    return pred, total, last


def test_receiver_zero_frozen_scores():
    report = json.loads((settle.HERE / "ordinary.json").read_bytes())
    manifest = json.loads((settle.VIEW / "manifest.json").read_bytes())
    keys = ["1892001", "1892002", "1892003"]
    assert sorted(report) == sorted(manifest["cases"]) == keys
    for key, (source, head, lab, opening, rate) in zip(
        keys, settle.read(replay=True), strict=True
    ):
        receipt = manifest["cases"][key]
        assert source == key and "seed" not in head
        assert [s["receiver"] for s in receipt["seals"]] == [0, 319]
        assert len({s["active_sha256"] for s in receipt["seals"]}) == 1
        assert all(
            s["last_repair"] == receipt["writes"] < s["last_receipt"] == s["seal"] - 1
            for s in receipt["seals"]
        )
        stats = report[key]
        assert min(receipt["writes"], 24) == len(lab) == stats["labels"] == 24
        pred, n, m = audit(head, lab, opening)
        assert stats["gains"] == n and stats["last"] == m
        observed = rate[1:]
        error = observed - pred["full"]
        assert error.shape == (23, 162, 4) and error.size == stats["count"]
        # Provenance only, after the forecasts are fixed. One loop detector
        # per corner and component, even when six homes receive its copies.
        stream = np.random.default_rng(int(key))
        stream.integers(7, size=320)
        stream.permutation(320)
        noise = stream.standard_normal((24, 2088))[1:, 960:1608].reshape(error.shape)
        np.testing.assert_allclose(error, sqrt(3) * noise, atol=1e-9, rtol=0)
        chi = np.sum((error / sqrt(3)) ** 2)
        z = (chi - error.size) / sqrt(2 * error.size)
        np.testing.assert_allclose(
            [chi, z], [stats["chi_square"], stats["z"]], rtol=0, atol=1e-9
        )
        assert stats["compatible"] == (abs(z) < 4)
        assert set(stats["rivals"]) == set(pred) - {"full"}
        for name, row in stats["rivals"].items():
            # Gaussian log ratio as expectation plus innovation, without
            # subtracting two large fitted residual sums.
            signal = pred["full"] - pred[name]
            expected = np.sum(signal**2) / 6
            score = expected + np.sum(signal * error) / 3
            np.testing.assert_allclose(
                [expected, score],
                [row["expected"], row["log_ratio"]],
                rtol=0,
                atol=1e-9,
            )
            assert row["separated"] == (abs(z) < 4 and score > log(900))


def test_reversing_later_offers_cannot_change_earlier_predictions():
    # A diagnostic intervention only. Run the complete Thread protocol
    # with its existing exchange switch. No outputs enter the three scores.
    key, head, lab, opening, rate = next(r for r in settle.read() if r[0] == "1892003")
    label = 12
    # Run both sides on this numerical build. Check the baseline against
    # the archived prefix separately. The full archive test above still
    # requires the original digest and both receiver seals.
    control_run = law.simulate(2, int(key), late=True)
    baseline, meters, _, original_seal = law.deliver(*control_run, 0)
    assert original_seal["last_repair"] == baseline["passes"] >= 24
    prior, inputs = window.through(baseline, meters, 24)
    assert prior == head
    np.testing.assert_array_equal(inputs["lab"], lab, strict=True)
    np.testing.assert_array_equal(inputs["lo"][0] - inputs["hi"][0], opening)
    np.testing.assert_allclose(meters["rate"][:24], rate, rtol=0, atol=1e-10)
    with versions.active_reads(law.trigger):
        sample = law._tag(
            *law.shuttle.simulate(
                2, int(key), 0, late=True, exchange=(label, np.arange(480))
            )
        )
    alt, tape, _, seal = law.deliver(*sample, 0)
    assert seal["last_repair"] == alt["passes"] >= 24
    info, prefix = window.through(alt, tape, 24)
    axis = prefix["lo"][0] - prefix["hi"][0]
    assert np.array_equal(axis, opening)
    assert np.array_equal(lab[:label], prefix["lab"][:label])
    original = sphere._codes(head).reshape(320, 24, 3)
    changed = sphere._codes(info).reshape(320, 24, 3)
    assert np.array_equal(original[:, : label - 1], changed[:, : label - 1])
    assert not np.array_equal(original[:, label - 1], changed[:, label - 1])
    assert np.array_equal(meters["rate"][:label], tape["rate"][:label])
    assert np.max(abs(meters["rate"][label] - tape["rate"][label])) > 1
    actual = forecast.predictions(head, lab, opening)[0]
    control = forecast.predictions(info, prefix["lab"], axis)[0]
    for name in actual:
        # Index zero forecasts label 2. Changing the label-12 gains can
        # first change a loop report at label 13.
        np.testing.assert_allclose(
            actual[name][: label - 1], control[name][: label - 1], rtol=0, atol=1e-11
        )
    assert np.max(abs(actual["full"][label - 1] - control["full"][label - 1])) > 1
