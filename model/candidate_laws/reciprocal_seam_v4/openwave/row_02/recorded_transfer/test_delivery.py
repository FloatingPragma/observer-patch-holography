"""Cross-check the booking, observer-only predictions and work balance."""

import numpy as np
import pytest

from . import detector as d, read
from .__main__ import replay
from ....dynamics import WORK_PER_PHASE


@pytest.fixture(scope="module", params=[0, -1])
def setup(request):
    field = request.param
    return field, *d.apparatus(field)


def test_timing_and_response_rank(setup):
    _, s, gates, lower, basis = setup
    for j, rank in enumerate((1, 1, 1, 2, 2, 3)):
        branches = d.booking(s, gates, basis, j)
        refused, parked, sent = branches
        np.testing.assert_allclose(refused+parked, np.column_stack(
            [s.evolve(j, col) for col in basis.T]), atol=1e-12)
        assert np.linalg.matrix_rank(parked, tol=1e-10) == rank
        for arm in (parked, sent):
            np.testing.assert_allclose(arm.conj().T @ arm+refused.conj().T @ refused,
                                       np.eye(3), atol=1e-12)
        park, deliver = d.detector(gates, lower, branches, j)
        contrasts = np.einsum("rtij,kji->rtk", deliver-park, d.pilots()).real
        values = np.linalg.svd(contrasts[:, :d.TRAIN], compute_uv=False)
        assert np.all((values > 1e-10).sum(axis=1) == rank**2)
    assert min(values[:, -1]) > .0025
    for x, first in zip(contrasts, (5, 4), strict=True):
        assert abs(x[:first-1]).max() < 1e-12
        assert abs(x[first-1]).max() > 2*read.ERROR


def test_hidden_coherence_and_leaf_price(setup):
    field, s, gates, lower, basis = setup
    _, parked, sent = d.booking(s, gates, basis, 5)
    admit = parked.conj().T @ parked
    left, right = d.matched(admit)
    for rho in (left, right):
        np.testing.assert_allclose(np.linalg.eigvalsh(rho), [1/12, 1/3, 7/12])
        np.testing.assert_allclose(rho.diagonal(), np.ones(3)/3)
        q = d.ranges.Q
        np.testing.assert_allclose(q.T @ rho @ q, np.eye(2)/3, atol=1e-12)
    assert abs(np.trace(admit @ (left-right))) < 1e-12
    # Uniform vacancy inside each charge configuration. Test the full sector.
    block = (lower[:, None, :] == lower[None, :, :]).all(axis=-1)/3
    assert np.linalg.matrix_rank(block) == 20
    for gate in gates:
        np.testing.assert_allclose(block @ gate, gate @ block, atol=1e-12)
    delta = basis @ (left-right) @ basis.T
    for proj in (block, np.eye(len(block))-block):
        assert np.linalg.norm(proj @ delta @ proj) < 1e-12
    # All three lower labels survive. Only link 01 has a field jump.
    for i, word in enumerate(s.words):
        if word[:2] != (0, 5):
            continue
        moved = s.swaps[2, i]
        assert s.words[moved] == (5, 0, *word[2:])
        assert s.fluxes[i][2] == -field
        change = np.subtract(s.fluxes[moved], s.fluxes[i])
        np.testing.assert_array_equal(change, [0, 0, -3, 0, 0])
    h = s._generator(s.layers[1])
    cost = sent.conj().T @ h @ sent-parked.conj().T @ h @ parked
    np.testing.assert_allclose(cost, (9+6*field)/108*admit, atol=1e-12)


def test_action_by_independent_delay_and_switches(setup):
    _, s, gates, _, basis = setup
    branches = d.booking(s, gates, basis, 5)
    effects, weights = d.meters(s, gates, branches)
    a, b = gates
    ha, hb = [s._generator(layer) for layer in s.layers]
    u = a @ b
    mean = (hb+b.conj().T @ ha @ b)/2
    # Independent spectral sum for four uniform waits, without binary averaging.
    values, v = np.linalg.eig(u)
    ratio = values.conj()[:, None]*values
    off = ~np.eye(len(u), dtype=bool)
    assert abs(1-ratio[off]).min() > .0007
    z = ratio[off]
    factor = np.eye(len(u), dtype=complex)
    factor[off] = ((1-z**2048)/(2048*(1-z)))**4
    m = v.conj().T @ mean @ v
    finite = v @ (m*factor) @ v.conj().T
    conserved = v @ np.diag(m.diagonal()) @ v.conj().T
    assert 2*np.linalg.norm(finite-conserved) < 1e-6
    for arm, scores in zip(branches[1:], effects, strict=True):
        np.testing.assert_allclose(weights @ scores.reshape(10, -1),
                                   (arm.conj().T @ finite @ arm).ravel(), atol=1e-11, rtol=0)
        launch = arm @ np.array([1, 1j, -1])
        x = launch/np.linalg.norm(launch)
        ledger = np.vdot(x, hb @ x)
        for k in range(18):
            active = (k+1) % 2
            live = s.work(x, s.layers[active])["total"]/WORK_PER_PHASE
            assert abs(ledger-live) < 1e-12
            x = gates[active] @ x
            ledger += (-1)**k*np.vdot(x, (ha-hb) @ x)


def test_receiver_predictions_and_negative_controls():
    reports, panels = replay()
    total = 0
    for rows, panel in zip(reports, panels, strict=True):
        total += sum(x.size for x in [*panel["pilots"], *panel["held"], panel["control"],
                                      panel["directions"], panel["signs"]])
        for r in range(2):
            assert read.tag_margin(panel, r)["margin"] > .0014
            assert read.rank_margin(rows, r) > .061
            for label, row in rows.items():
                answer = row["forecasts"][r]
                assert answer["signs_agree"]
                if label in d.DIRECTIONS:
                    continue
                assert answer["confirmed"] and answer["reject_half"]
                assert answer["hits"] == 4
                if " at " in label:
                    h = float(label.split()[-1])
                    lo, hi = answer["depth"]
                    assert .92*h < lo < h < hi < 1.08*h
            p, q = (rows[k]["forecasts"][r] for k in ("minus", "plus"))
            assert read.overlaps(p["admission"], q["admission"])
            assert p["price"][1]+.033 < q["price"][0] < 0
            assert rows["minus"]["direct_price"][1]+.034 < rows["plus"]["direct_price"][0]
        flags, histories, scores = panel["pilots"]
        with pytest.raises(ValueError, match="Insufficient"):
            read.predictor((flags, histories*0, scores), panel["weights"], 0, panel["signs"][:9])
    assert total == 18382 < read.BUDGET


def test_decline_invalid_readings():
    for invalid in ([-1], [True], [d.DRAWS+1], [1.5]):
        with pytest.raises(ValueError, match="Invalid"):
            read.rate(invalid)
    with pytest.raises(ValueError, match="Missing"):
        read.contrast(np.zeros(64, dtype=int))
    with pytest.raises(ValueError, match="unresolved"):
        read.price(.01, .01, 1, .02)
    assert read.depth([1, 1, 1, 0], read.MODE_ERROR) is None


def test_source_tags_are_not_orthogonal_events():
    a, c = (d.ranges.ARMS[k] for k in ("twinA", "centre"))
    np.testing.assert_allclose(np.linalg.eigvalsh(a), [0, .2, .8], atol=1e-12)
    np.testing.assert_allclose(c, np.eye(3)/3)
    assert np.isclose(abs(np.linalg.eigvalsh(a-c)).sum()/2, 7/15)
    assert np.linalg.eigvalsh(2.4*c-a).min() > -1e-12
    assert np.exp(-5_000_000*.0014**2) < .000056
