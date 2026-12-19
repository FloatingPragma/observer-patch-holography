"""Controls using only published packets, forecast tables and owner outcomes."""

import json

import numpy as np
import pytest

from ..compass import archive, orbit
from . import delivery, forecast, score


def test_trigger_is_not_optional():
    info, _ = archive.inputs("L3-1573001")
    n = len(info["faces"])
    code = delivery.sphere._codes(info).reshape(n, -1, 3)
    mask = delivery.law.trigger(code).T
    homes, reset = delivery.residents(info, mask)
    i = np.flatnonzero(reset > 0)[0]
    mask[reset[i] - 1, homes[i]] = False
    with pytest.raises(AssertionError):
        delivery.residents(info, mask)


def test_preparation_wipes_earlier_turns():
    # Algebra control only. Use actual 22-write settings, one last reset and a
    # zero-length late window. Nothing from this fixture enters the score.
    info, tape = archive.inputs("L3-1573001")
    T = info["passes"]
    d = dict(
        homes=np.array([0, 1]),
        reset=np.array([9, T]),
        seal=np.array([T + 42, T + 42]),
        port=np.zeros((T, 2, 3), int),
        angle=tape["lo"][:, :6].reshape(T, 2, 3).copy(),
        q=np.zeros((0, 2)),
        mean=np.zeros(0),
    )
    p, dp, skip, _ = forecast.propagate(d)
    d["angle"][:9] += np.pi / 2
    d["angle"][:, 1] -= 0.7
    np.testing.assert_array_equal(forecast.propagate(d)[0], p)
    np.testing.assert_array_equal(dp, 0)
    np.testing.assert_allclose(skip[1], 0.5, rtol=0, atol=1e-12)
    d["angle"][-1, 0] += 0.7
    assert abs(forecast.propagate(d)[0][0, 0] - p[0, 0]) > 1e-5


def test_tangent_and_clock_alias():
    for key, f in score.read():
        for i in (0, 1):
            p = f["prob"][:, 1 + i * len(forecast.GRID) :]
            central = (p[:, 4] - p[:, 3]) / (2.0e-6)
            wider = (p[:, 5] - p[:, 2]) / (2.0e-5)
            np.testing.assert_allclose(
                (100 * central - wider) / 99, f["dp"][:, i], atol=3e-6, rtol=0
            )
        # Relative scalar phase affects the same final fringe for either
        # history of scalar pulses. Only the integrated exposure differs.
        np.testing.assert_allclose(
            f["dp"][:, 3] * f["accumulated"][:, 1],
            f["dp"][:, 4] * f["accumulated"][:, 0],
            rtol=1e-12,
            atol=1e-9,
        )


def test_independent_homes_and_realized_assignment():
    for key, f in score.read():
        head, _ = archive.inputs(key)
        selected = f["choose"]
        group = set(f["homes"][selected])
        assert all(not group.intersection(head["neighbors"][h]) for h in group)
        assert len(group) == len(selected)
        assert np.all(f["stop"] - np.maximum(22, f["reset"][selected]) >= 6)
        p = f["tables"]
        base = p[:, :, :, 0]
        radius = np.linalg.norm(p[:, :, :, 1:], axis=-1)
        assert min((base - radius).min(), (1 - base - radius).min()) >= -1e-10
        ids = f["position"]
        np.testing.assert_allclose(
            (base + p[:, :, :, 1])[np.arange(len(ids)), :, ids],
            f["prob"][selected][:, [0, 8, 9, 10, 18, 19, 20]],
            rtol=0,
            atol=1e-10,
        )


def test_challenge_dependence_breaks_bound():
    for _, f in score.read():
        attacks = []
        for table in f["tables"][:8]:
            p = orbit.reference(table[0])
            a = table[3]
            w = orbit.factors(p, a)[0]
            d = w[:, 1] - w[:, 0]
            mean = (w[:, 0] + d * a[:, 0]).mean()
            # Maximize over a single arbitrary shared phase.
            phasor = d * (a[:, 1] + 1j * a[:, 2])
            assert mean + abs(phasor.mean()) < 1
            # Allowing the phase to see the assignment breaks the bound.
            attacks.append(mean + np.mean(abs(phasor)))
        assert max(attacks) > 1.03


def test_census_and_likelihood_from_owners():
    report = json.loads((delivery.HERE / "results.json").read_bytes())
    packet = json.loads(score.SIGNS.read_bytes())
    total = np.zeros(2 * len(forecast.GRID))
    count = 0
    for key, f in score.read():
        signs = packet["signs"][key]
        y = np.array([signs[str(k)] for k in f["homes"]])
        assert len(y) == len(signs)
        count += len(y)
        observed = (1 + y[:, None] * (2 * f["prob"] - 1)) / 2
        total += np.sum(np.log(observed[:, 0] - orbit.PAD)) - np.log(
            observed[:, 1:] + orbit.PAD
        ).sum(0)
    assert report["fixed"]["rows"] == count == 3796
    np.testing.assert_allclose(
        total,
        report["fixed"]["local"] + report["fixed"]["spatial_mean"],
        rtol=0,
        atol=1e-9,
    )


def test_owner_sign_and_receipt_timing_are_bound():
    key, f = next(score.read())
    assert not ({"roots", "signs"} & f.keys())
    owners = json.loads(score.SIGNS.read_bytes())
    with np.load(score.SIGNS.with_suffix(".npz")) as src:
        proofs = dict(src)
    answers = np.array(list(owners["signs"][key].values()))
    score.checks(key, f, answers, proofs)
    answers[0] *= -1
    with pytest.raises(ValueError, match="owner commitment"):
        score.checks(key, f, answers, proofs)
    answers[0] *= -1
    f["seal"][0] -= 1
    with pytest.raises(ValueError, match="terminal label"):
        score.checks(key, f, answers, proofs)
