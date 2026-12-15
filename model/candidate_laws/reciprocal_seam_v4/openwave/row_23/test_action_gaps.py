"""Compare the sign-weighted line experiment with two direct duration changes."""

import json
import numpy as np
from scipy.linalg import expm

from . import action_gaps as a


def test_unforced_sweep_slopes():
    saved = json.loads(a.OUT.read_bytes())
    data = a.report()
    s, f, _, _, _ = a.edge.apparatus()
    w, u = a.edge.spectrum(f)
    price = np.stack([s._generator(layer) for layer in s.layers])
    np.testing.assert_allclose(a.scores(s), price, atol=1e-14, rtol=0)
    assert (
        data["manifest_sha256"] == saved["manifest_sha256"] == a.edge.p.c.waves.step.PIN
    )
    assert list(data["holders"]) == saved["holders"] == list(a.edge.p.PATH)

    # Independent local derivative of each sweep phase. No signed measurement,
    # random waiting times, held-line predictor or action diagonal is used here.
    def phases(durations):
        left, right = [expm(-1j * t * h) for t, h in zip(durations, price, strict=True)]
        return a.edge.spectrum(right @ left)[0]

    step = 1e-6
    derivatives = np.stack(
        [(phases(1 + z) - phases(1 - z)) / (2 * step) for z in step * np.eye(2)]
    )
    # At either stop averaging individually recorded odd tests leaves the
    # unweighted input uniform. The weighted average realizes each price.
    eye = np.eye(len(w))
    before = f @ f.conj().T / len(w)
    for live, expected in zip(s.layers, price, strict=True):
        total = np.diag(s.electric) @ before
        for k in live:
            yes = (eye - eye[s.swaps[k]]) / 2
            used = yes @ before @ yes
            other = (eye - yes) @ before @ (eye - yes)
            np.testing.assert_allclose(used + other, before, atol=1e-13, rtol=0)
            total += np.pi / 2 * used
        np.testing.assert_allclose(total, expected / len(w), atol=1e-13, rtol=0)

    gaps = w[None, :] - w[:, None]
    assert np.min(abs(np.angle(np.exp(1j * gaps))) + np.eye(66)) > 0.000863
    for a1, b1 in zip(data["comparisons"], saved["comparisons"], strict=True):
        np.testing.assert_allclose(a1["forecast"], b1["forecast"], atol=1e-10, rtol=0)
        np.testing.assert_allclose(
            a1["wrong_drive"]["action"], b1["wrong_drive"]["action"], atol=1e-10, rtol=0
        )
    for row, old in zip(data["lines"], saved["lines"], strict=True):
        i, j = row["levels"]
        dist = np.abs(np.angle(np.exp(1j * (gaps - row["centre"]))))
        assert dist[i, j] < 5.1e-9
        dist[i, j] = np.inf
        assert dist.min() > 0.000115
        for key in ("sharp", "driven"):
            np.testing.assert_allclose(
                row["records"][key], old["records"][key], atol=5e-10, rtol=0
            )
        assert min(abs(a.edge.decode(row["records"]["sharp"]))) > 0.000058
        raw, two = a.edge.decode(row["records"]["driven"])[0]
        assert np.linalg.norm(raw - two) > 1.5e-6
        for rec in (row, old):
            y = rec["inferred"]
            np.testing.assert_allclose(
                y["action"], derivatives[:, j] - derivatives[:, i], atol=5e-8, rtol=0
            )
            assert abs(y["frequency"] - gaps[i, j]) < 1e-9
            assert abs(y["chi"] - 1 / 108) < 1e-9
            assert abs(y["sweep"] - sum(y["action"])) < 1e-12


def test_price_is_not_the_gap():
    data = json.loads(a.OUT.read_bytes())
    for group in data["comparisons"]:
        k = group["held"]
        assert abs(group["determinant"]) > 0.039
        y = np.array(group["forecast"])
        np.testing.assert_allclose(
            y, data["lines"][k]["inferred"]["action"], rtol=0, atol=1e-9
        )
        bad = group["wrong_drive"]
        assert abs(bad["chi"] - 1.25 / 108) < 1e-9
        assert np.linalg.norm(y - bad["action"]) > 0.009
    witness = data["lines"][-1]["inferred"]
    assert 0.47 < witness["frequency"] < 0.48
    assert max(witness["action"]) < -0.053 and min(witness["action"]) > -0.059
    # Any positive time weights with sum <=90 fail even with turn aliases.
    assert 90 * (0.059 + 0.00016) < 2 * np.pi - 0.48
