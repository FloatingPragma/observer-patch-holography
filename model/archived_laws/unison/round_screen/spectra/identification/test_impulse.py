"""Audit what an isolated launch does and does not determine."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import pytest
from scipy.sparse import eye

from model.candidate_laws.unison.round_screen import crests, geometry, law, receive
from model.candidate_laws.unison.round_screen.spectra.identification import (
    impulse, ranging, restoring,
)


def calibration():
    here = Path(__file__).parent
    with np.load(here / "launch.npz", allow_pickle=False) as data:
        prefix = data["response"]
    study = json.loads((here / "ranging.json").read_bytes())
    roll = json.loads((here / "impulse.json").read_bytes())
    assert sha256(prefix.astype("<f8").tobytes()).hexdigest() == study["prefix_sha256"]
    assert roll["levels"][3]["training"] == study["training"]
    log, _, receipts = receive.both(1804)
    assert study["training"]["pulse"]["active"] == receipts["first"]["active_sha256"]
    return np.array(log["faces"]), prefix


def test_independent_operator_after_fitting_without_geometry(monkeypatch):
    faces, prefix = calibration()
    chart = geometry.chart
    with monkeypatch.context() as m:
        m.setattr(geometry, "chart", lambda _: pytest.fail("metric used in identification"))
        learned, stats = impulse.identify(faces, prefix)
    assert stats["coefficients"] == 46 and stats["least"] > .12
    assert stats["asymmetry"] < 1e-12
    assert np.max(abs(impulse.propagate(learned, prefix[0], 24)-prefix)) < 1e-12
    surface = chart(faces)
    g = restoring.matrix(surface)
    pin = np.sqrt(1.5)/(2*surface.radius)
    independent = law.H**2 * (g.T @ g + pin**2 * eye(len(surface.area)))
    assert abs(independent-learned).max() < 1e-12
    spectrum = impulse.frequencies(learned)
    assert abs(spectrum["bounds"][0] - (law.H*pin)**2) < 1e-12
    np.testing.assert_allclose(spectrum["angle"][1:4], .092239870701, atol=1e-11)
    assert spectrum["residual"] < 1e-12
    with pytest.raises(ValueError, match="unresolved"):
        impulse.identify(faces, prefix[:2])


def test_changed_edge_fits_prefix_and_breaks_other_source():
    faces, prefix = calibration()
    learned, _ = impulse.identify(faces, prefix)
    changed = ranging.witness(learned, crests.A)
    assert np.max(abs(impulse.propagate(changed, prefix[0], 24)-prefix)) < 1e-12
    x = np.zeros(learned.shape[0])
    x[list(crests.A)] = [1., -1.]
    assert np.linalg.norm((learned-changed) @ x) > .05
    # Relabel contacts before the fit.
    perm = np.random.default_rng(108).permutation(len(x))
    inputs = np.empty_like(prefix)
    inputs[:, perm] = prefix
    permuted, _ = impulse.identify(perm[faces], inputs)
    assert abs(permuted[perm][:, perm]-learned).max() < 1e-12


def test_global_search_matches_direct_signed_least_squares_and_ties():
    rng = np.random.default_rng(4101)
    response = rng.normal(size=(11, 6, 2))
    edges = np.array([[0, 1], [1, 2], [1, 3], [4, 5]])
    x = rng.normal(size=(9, 2))
    scores = []
    for a, b in edges:
        for i in range(len(x)):
            model = np.zeros_like(x)
            model[i:] = response[:len(x)-i, a] - response[:len(x)-i, b]
            gain = np.linalg.lstsq(model.reshape(-1, 1), x.ravel(), rcond=None)[0].item()
            scores.append((np.linalg.norm(x-gain*model), i+1, [a, b] if gain >= 0 else [b, a]))
    result = ranging.locate(response, x, edges)
    for (error, opening, edge), match in zip(sorted(scores)[:2], ("estimate", "competitor")):
        row = result[match]
        assert row["error"] == pytest.approx(error)
        assert row["opening"] == opening and row["edge"] == edge
    paired = np.array([[0, 1], [1, 0]])
    assert ranging.locate(response, x, paired)["estimate"] is None


def test_uniform_squared_frequency_has_no_resolved_constant_offset():
    rows = json.loads(Path(impulse.__file__).with_suffix(".json").read_bytes())["levels"]
    assert [r["level"] for r in rows] == list(range(5))
    for left, right in zip(rows, rows[1:]):
        lo, hi = left["oscillator"]["bounds"]
        other_lo, other_hi = right["oscillator"]["bounds"]
        intercept = np.array([4*other_lo-hi, 4*other_hi-lo])/3
        assert intercept[0] <= 0 <= intercept[1]
        assert np.max(abs(intercept)) < 5e-15


def test_recover_remote_edge_without_future_samples_or_control():
    faces, prefix = calibration()
    report = ranging.compare(faces, prefix)
    assert report["quiet"]["crest"] is None
    assert report["disabled"]["crest"] is None
    assert report["disabled"]["changed"] == 82
    assert report["disabled"]["raw"] == 78
    assert len(report["live"]) == 5
    assert sum(row["lags"] for row in report["live"]) == 522
    matrix, _ = impulse.identify(faces, prefix)
    response, local = ranging.templates(matrix, 0, crests.A)
    records = json.loads(crests.RESULT.read_bytes())["live"]
    for row, raw in zip(report["live"], records, strict=True):
        reading = row["measured"]
        assert reading["crest"] == row["matched_crest"]
        assert max(row["errors"]) < 1e-11
        assert reading["relative_error"] < .0022
        assert reading["correct_windows"] == 192
        assert row["legs"][0] == row["legs"][1]
        assert row["relay_clock"]["age"] == row["opening"] - 1
        for key in ("at_confirmation", "later"):
            pick = reading[key]
            assert pick["estimate"]["opening"] == row["opening"]
            assert pick["estimate"]["edge"] == row["sites"]
            assert pick["margin"] > (10 if key == "at_confirmation" else 5900)
        # Discard all rates after the first confirmation before replay.
        cutoff = reading["crest"] + 1
        samples = ranging.trace(raw, crests.A)[:cutoff]
        early = ranging.decode(samples, True, impulse.sides(faces), response, local, local)
        assert early["at_confirmation"] == reading["at_confirmation"]
