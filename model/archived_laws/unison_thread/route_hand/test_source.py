"""Check the central decomposition before and after the reverse crossing."""

import json

import numpy as np
import pytest

from . import collect, forecast, source


def test_gain_phase_from_either_end_and_clock():
    # The cumulative gain at the second departure home after labels 1,2,3,4
    # is +1,0,0,+1. Integrate labels 2,3,4 only. Change the earlier gain
    # and verify the initial electric stock is counted for all three steps.
    words = np.array([[28, 12, 40, 28], [12, 28, 40, 12]]).reshape(2, 4, 1)
    lab = np.tile([[1], [0]], (4, 1, 1))
    r = dict(cut=[0, 1], moves=[[2, 0, 0, 1], [5, 0, 1, 0]])
    assert source.integral(r, words, lab) == 1
    words[:, 0, 0] = 40
    assert source.integral(r, words, lab) == -2
    words[0, 1, 0] = 40
    with pytest.raises(ValueError, match="gain discrepancy"):
        source.integral(r, words, lab)


def test_actual_prefix_explicit_return_link():
    key = "L3-1573002"
    info, tape = collect.archive.inputs(key)
    kept, _, _ = collect.rows(info, tape["lab"], False)
    rows = [r for r in kept if r["cut"][1] - r["cut"][0] == 1]
    words = source.sphere._codes(info).reshape(len(info["faces"]), -1, 3)
    phases = [source.integral(r, words, tape["lab"]) for r in rows]
    assert min(phases) < 0 < max(phases)
    seqs = forecast.forecast.transforms(info, tape, rows)
    estimates = forecast.calculate(info, tape, rows)
    for r, k, seq, (p, err, _, _) in zip(rows, phases, seqs, estimates, strict=True):
        a, b = r["cut"]
        crossed = [ix for ix, (kind, _, _) in enumerate(seq) if kind == "cross"]
        earlier = seq[crossed[a]][1].conj().T
        later = seq[crossed[b]][1]
        gain = np.diag(np.exp(1j * k * np.array([1 / 9] * 3 + [-1 / 6] * 2)))
        assert err < forecast.PAD
        for name, link in (
            ("gain_only", earlier @ gain),
            ("force_only", later @ gain.conj().T),
        ):
            v = forecast.PLUS
            for ix, (_, m, _) in enumerate(seq):
                v = (link if ix == crossed[b] else m) @ v
            assert p[name] == pytest.approx(
                abs(np.vdot(forecast.TEST[r["j"] % 2], v)) ** 2, abs=1e-8, rel=0
            )


def test_stored_scores():
    result = source.report()
    assert result == json.loads((collect.HERE / "split.json").read_bytes())
    assert result["all"]["n"] == 829 and result["no_like"]["n"] == 294


def test_ring_product_on_both_orientations():
    """Directly multiply the force drifts in the actual 22-write prefix."""
    from ...unison_loom import connection as field, reader

    info, tape = collect.archive.inputs("L3-1573002")
    kept, _, _ = collect.rows(info, tape["lab"], False)
    rows = [r for r in kept if r["cut"][1] - r["cut"][0] == 1]
    words = source.sphere._codes(info).reshape(len(info["faces"]), -1, 3)
    mesh = field.Mesh(info)
    axes = forecast.setup(info)[-1]
    angle = (tape["lo"][0] - tape["hi"][0]) / (2 * np.sqrt(3))
    u = reader.pulses(forecast.ports.H[axes], angle)
    e = np.zeros_like(u)
    force = np.zeros_like(u)
    links, drifts = {}, {}
    for t, lab in enumerate(tape["lab"], 1):
        links[t] = u
        gradient = mesh.force(u)
        force = force - gradient / 3
        drifts[t] = field.drift(force)
        gain = forecast._paths(mesh.ends, lab, words[:, t - 1].astype(int))[2]
        u, e = mesh.step(u, e, gain, gradient=gradient)
    orientations = set()
    for row in rows:
        k = source.integral(row, words, tape["lab"])
        a, b = row["cut"]
        start, edge, i, j = row["moves"][a]
        end = row["moves"][b][0]
        explicit = links[start][edge]
        for t in range(start, end):
            explicit = explicit @ drifts[t][edge]
        later = links[end][edge]
        orientations.add(j > i)
        if j > i:
            explicit = explicit.conj().T
            later = later.conj().T
        removed = np.diag(np.exp(-k * np.diag(field.Y) / 3)) @ later
        np.testing.assert_allclose(removed, explicit, rtol=0, atol=1e-12)
    assert len(rows) == 97 and orientations == {True, False}
